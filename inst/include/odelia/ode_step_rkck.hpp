// -*-c++-*-
#ifndef ODELIA_ODE_STEP_RKCK_HPP_
#define ODELIA_ODE_STEP_RKCK_HPP_

#include <algorithm>
#include <array>
#include <vector>
#include <cstddef>
#include <type_traits>
#include <XAD/XAD.hpp>
#include <odelia/adjoint.hpp>
#include <odelia/ode_interface.hpp>
#include <odelia/ode_substeps.hpp>
#include <odelia/ode_util.hpp>

namespace odelia {
namespace ode {

// Cash-Karp 4(5). A step that substeps a System's subsystem is
// SubsystemSubsteps', on this tableau.
template <class System>
class Step : public SubsystemSubsteps<Step<System>, System> {
  friend class SubsystemSubsteps<Step<System>, System>;
public:
  using value_type = typename System::value_type;
  using state_type = std::vector<value_type>;

  // The row a step's rate evaluations solve into and the first rates a step
  // carried in are solved_row and carried_rates (ode_interface.hpp).

  void resize(size_t size_);
  size_t order() const;
  // Cash-Karp's solution is stable for h times a real rate down to -3.735.
  static constexpr double stability_limit = 3.735;
  // `solved` is the row this step is about to create: what its rate evaluations
  // solve for goes in, in solved_row's order, and nothing is asked of the System
  // about where it is.
  //
  // Or the row an earlier run already created, where a caller hands a CONST one:
  // the stages then LOAD what that run solved instead of solving again. Which of
  // the two happens is the constness of what was handed over and nothing else --
  // the rule `solved_scope` already follows one level down -- so there is no mode
  // here to keep, and none to hold a stale answer to.
  //
  // `substeps`, where the step substeps the System's subsystem, holds them, and
  // `inputs` are the subsystem's at the step's start.
  template <class Row>
  void step(System& system, Row& solved,
            double time, double step_size,
	    state_type &y,
	    state_type &yerr,
	    const state_type &dydt_in,
	    state_type &dydt_out,
            const subsystem_substeps* substeps = nullptr,
            const state_type& inputs = {});

  // The step transposed, for as many output adjoints as are handed in: one
  // recording of the whole step, swept once per output (see adjoint_batch). The
  // active System is the walk's, held across every step of one width.
  //
  // `k1` is how the run took this step's first rates where the step before
  // carried them, and null where the run derived them afresh at `time`.
  // `substeps` holds the row's substeps where the step substepped the System's
  // subsystem.
  void step_adjoint(adjoint_system<System>& active,
                    const solved_row<System>& solved,
                    const carried_rates<System>* k1,
                    double time, double step_size,
                    const state_type &y, const adjoint_batch& lambda_out,
                    adjoint_batch& lambda_in, adjoint_batch& parameter_adjoint,
                    const subsystem_substeps* substeps = nullptr);
  // The same with the first rates derived afresh, which is what a caller
  // transposing one step on its own has: no step before it to carry them.
  void step_adjoint(adjoint_system<System>& active,
                    const solved_row<System>& solved,
                    double time, double step_size, const state_type& y,
                    const adjoint_batch& lambda_out, adjoint_batch& lambda_in,
                    adjoint_batch& parameter_adjoint) {
    step_adjoint(active, solved, nullptr, time, step_size, y, lambda_out,
                 lambda_in, parameter_adjoint);
  }

  // Rate evaluations the sweeps since the last clear have recorded, counted where
  // they are recorded rather than added up as a total the loop could disagree
  // with. Six a step, whatever the output count, because the step is recorded once
  // and swept per output. A term entering once a step where it belongs once a stage
  // divides this by six, and no gradient check can see that, because a tangent and
  // a sweep apply the same multiplier.
  std::size_t recorded_rates = 0;

  static const bool can_use_dydt_in = true;
  static const bool first_same_as_last = true;

private:
  // The tableau, written once and used at whatever scalar the caller holds its
  // rates in: the forward step and the recording its transpose is taken from
  // both step through these, so the two cannot come apart -- except in the last
  // place, where the compiler contracts a * b + c into a fused multiply-add.
  // It can do so for doubles but not through the adjoint scalar's operators, so
  // under contraction (clang's default) a stage state the recording builds can
  // be an ulp from the one the step stepped through; with -ffp-contract=off the
  // two are bit-identical.
  //
  // Y_i for stage i, into `out`: y at stage 0, and y plus the combination of the
  // earlier stage rates above that. Callers pass 1..5; see stage_row for why the
  // stage-0 arms stay.
  template <class S>
  void stage_state(int i, const std::vector<S>& y,
                   const std::vector<std::vector<S>>& k, double h,
                   std::vector<S>& out) const;
  // And the state the step ends at, y + h * (c1 k1 + c3 k3 + c4 k4 + c6 k6).
  // k2 and k5 reach it only through the later stages. `out` may be `y`.
  template <class S>
  void step_end(const std::vector<S>& y, const std::vector<std::vector<S>>& k,
                double h, std::vector<S>& out) const;
  // And its error, h times the fifth- less the fourth-order weights, over
  // `out`'s length.
  template <class S>
  void step_error(const std::vector<std::vector<S>>& k, double h,
                  std::vector<S>& out) const;
  double stage_time(int i, double time, double h) const;
  const double* stage_row(int i) const;
  // stage_state for a stage count known at compile time: the same sums in the
  // same order, with the earlier-stage count a constant so the inner loop
  // unrolls, and the data pointers held rather than re-read through the nested
  // vectors after every store. stage_state dispatches here for stages 1..5.
  template <int I, class S>
  void stage_state_fixed(const std::vector<S>& y,
                         const std::vector<std::vector<S>>& k, double h,
                         std::vector<S>& out) const;

  // The tableau as SubsystemSubsteps reads it: stage 4 is at t + h, a step
  // carries six rate vectors, and the error reads none at the end state.
  static constexpr int last_stage = 4;
  static constexpr int stage_rates = 6;
  static constexpr bool error_reads_end_rates = false;
  static constexpr double stage_fraction(int i) { return ah[i - 1]; }
  static double end_weight(int i) {
    switch (i) {
      case 2: return c3;
      case 3: return c4;
      case 5: return c6;
      default: return 0.0;
    }
  }

  size_t size;
  std::vector<state_type> k{6};
  state_type ytmp;

  // Cash carp constants, from GSL.
  static constexpr double ah[5] = {1.0 / 5.0, 0.3, 3.0 / 5.0, 1.0, 7.0 / 8.0};
  static const double b21;
  static const double b3[];
  static const double b4[];
  static const double b5[];
  static const double b6[];
  static const double c1;
  static const double c3;
  static const double c4;
  static const double c6;

  // These are the differences of fifth and fourth order coefficients
  // for error estimation
  static const double ec[];
};

template <class System>
void Step<System>::resize(size_t size_) {
  size = size_;
  for (state_type& stage_rate : k) {
    stage_rate.resize(size);
  }
  ytmp.resize(size);
}

template <class System>
size_t Step<System>::order() const {
  // In GSL, comment says "FIXME: should this be 4?"
  return 5;
}

template <class System>
template <class Row>
void Step<System>::step(System& system,
                        Row& solved,
                        double time, double step_size,
                        state_type &y,
                        state_type &yerr,
                        const state_type &dydt_in,
                        state_type &dydt_out,
                        const subsystem_substeps* substeps,
                        const state_type& inputs) {
  const double h = step_size;

  // First-same-as-last: k1 is the previous step's dydt_out, so the step costs five
  // rate evaluations and a sixth at its end to hand the next step its own k1.
  //
  // A stage's rates, handed the slot it stores what it solves for into. A System
  // that solves for nothing is handed nothing and the branch compiles away.
  auto rates_at = [&](int i, const state_type& at, state_type& into) -> void {
    evaluate_stage<last_stage>(system, i, substeps != nullptr, [&] {
      if constexpr (SolvesForValues<System>) {
        ode::derivs(system, at, into, stage_time(i, time, h), solved, i - 1);
      } else {
        ode::derivs(system, at, into, stage_time(i, time, h));
      }
    });
    if constexpr (HasSubsystem<System>) {
      this->note_stage(i, system, at);
    }
  };

  std::copy(dydt_in.begin(), dydt_in.end(), k[0].begin());
  std::vector<double> subsystem_error;
  if (substeps == nullptr) {
    // The stages written out, each at a compile-time stage count, so the kernel
    // inlines into this function: a run-time stage index kept it out of line, a
    // call per stage. The same kernels stage_state dispatches to, so the sweep
    // still reverses exactly this arithmetic.
    stage_state_fixed<1>(y, k, h, ytmp); rates_at(1, ytmp, k[1]);
    stage_state_fixed<2>(y, k, h, ytmp); rates_at(2, ytmp, k[2]);
    stage_state_fixed<3>(y, k, h, ytmp); rates_at(3, ytmp, k[3]);
    stage_state_fixed<4>(y, k, h, ytmp); rates_at(4, ytmp, k[4]);
    stage_state_fixed<5>(y, k, h, ytmp); rates_at(5, ytmp, k[5]);
    step_end(y, k, h, y);
  } else if constexpr (HasSubsystem<System>) {
    subsystem_error = this->take_substepped_step(system, time, h, y, k, y,
                                                 *substeps, inputs, rates_at);
  } else {
    util::stop("Substepping needs a System with a subsystem");
  }
  // The sixth evaluation, with a slot of its own: see `solved_row`.
  if constexpr (SolvesForValues<System>) {
    ode::derivs(system, y, dydt_out, time + h, solved, end_stage);
  } else {
    ode::derivs(system, y, dydt_out, time + h);
  }

  step_error(k, h, yerr);
  // A substepped subsystem takes its error from the coupling.
  if constexpr (HasSubsystem<System>) {
    this->record_subsystem(system, y, k, dydt_out, yerr, subsystem_error);
  }
}

// The tableau row stage i's state combines the earlier stage rates with.
//
// The stage-0 entry is kept although no caller passes 0, and so are the stage-0
// arms of stage_time and stage_state. Dropping them and re-basing this table at
// stage 2 reads as tidying away unreachable code, and it is not: this function is
// pure and inlined, so the compiler may evaluate it above stage_state's own
// `i == 1` early return, and `rows[i - 2]` is then an out-of-bounds read of a
// stack array at i == 1. It costs nothing to keep the index at i - 1 and one
// entry in the table.
template <class System>
const double* Step<System>::stage_row(int i) const {
  const double* const rows[] = {&b21, b3, b4, b5, b6};
  return rows[i - 1];
}

template <class System>
double Step<System>::stage_time(int i, double time, double h) const {
  return i == 0 ? time : util::time_in_step(time, ah[i - 1], h);
}

template <class System>
template <class S>
void Step<System>::stage_state(int i, const std::vector<S>& y,
                               const std::vector<std::vector<S>>& k, double h,
                               std::vector<S>& out) const {
  if (i == 0) {
    std::copy(y.begin(), y.end(), out.begin());
    return;
  }
  switch (i) {
    case 1: return stage_state_fixed<1>(y, k, h, out);
    case 2: return stage_state_fixed<2>(y, k, h, out);
    case 3: return stage_state_fixed<3>(y, k, h, out);
    case 4: return stage_state_fixed<4>(y, k, h, out);
    default: return stage_state_fixed<5>(y, k, h, out);
  }
}

template <class System>
template <int I, class S>
void Step<System>::stage_state_fixed(const std::vector<S>& y,
                                     const std::vector<std::vector<S>>& k,
                                     double h, std::vector<S>& out) const {
  // Stage 1 keeps its single term grouped as b21 * h * k1: h * (b21 * k1)
  // rounds differently, and the reference numbers were blessed on this one.
  // Over y's own length, which is the whole state or a subsystem's.
  const size_t n = y.size();
  if constexpr (I == 1) {
    const S* const k0 = k[0].data();
    const S* const yp = y.data();
    S* const op = out.data();
    for (size_t q = 0; q < n; ++q) {
      op[q] = yp[q] + b21 * h * k0[q];
    }
    return;
  }
  const double* const b = stage_row(I);
  const S* kp[I];
  for (int m = 0; m < I; ++m) kp[m] = k[m].data();
  const S* const yp = y.data();
  S* const op = out.data();
  for (size_t q = 0; q < n; ++q) {
    // Summed in ascending stage, then one h. Cash-Karp's rows are dense, so
    // this is a sum over every earlier stage rather than a term for the
    // immediate predecessor.
    S combination = b[0] * kp[0][q];
    for (int m = 1; m < I; ++m) {
      combination += b[m] * kp[m][q];
    }
    op[q] = yp[q] + h * combination;
  }
}

template <class System>
template <class S>
void Step<System>::step_end(const std::vector<S>& y,
                            const std::vector<std::vector<S>>& k, double h,
                            std::vector<S>& out) const {
  const S* const k0 = k[0].data();
  const S* const k2 = k[2].data();
  const S* const k3 = k[3].data();
  const S* const k5 = k[5].data();
  const S* const yp = y.data();
  S* const op = out.data();
  const size_t n = y.size();
  for (size_t q = 0; q < n; ++q) {
    const S combination = c1 * k0[q] + c3 * k2[q] + c4 * k3[q] + c6 * k5[q];
    op[q] = yp[q] + h * combination;
  }
}

template <class System>
template <class S>
void Step<System>::step_error(const std::vector<std::vector<S>>& k, double h,
                              std::vector<S>& out) const {
  const S* const k0 = k[0].data();
  const S* const k2 = k[2].data();
  const S* const k3 = k[3].data();
  const S* const k4 = k[4].data();
  const S* const k5 = k[5].data();
  for (size_t q = 0; q < out.size(); ++q) {
    out[q] = h * (ec[1] * k0[q] + ec[3] * k2[q] + ec[4] * k3[q] +
                  ec[5] * k4[q] + ec[6] * k5[q]);
  }
}

// lambda_in[m] = (d y_end / d y)^T lambda_out[m] for the one step step() takes
// from y, and the parameter rows alongside it.
//
// ONE recording spans the whole step: its six rate evaluations and the
// combination closing them. What the sweep transposes is therefore the
// arithmetic the stepper performs, and no tableau is transposed by hand. The
// stage states are intermediates of the recording, so the step costs six model
// evaluations.
//
// The recording is derivs(), which is what the forward pass calls, so no System
// writes a transpose of its own; and the parameters ride in the same recording,
// so a stage the parameters reach carries their rows too.
template <class System>
void Step<System>::step_adjoint(adjoint_system<System>& active,
                                const solved_row<System>& solved,
                                const carried_rates<System>* k1,
                                double time, double step_size,
                                const state_type &y,
                                const adjoint_batch& lambda_out,
                                adjoint_batch& lambda_in,
                                adjoint_batch& parameter_adjoint,
                                const subsystem_substeps* substeps) {
  using scalar = adjoint_scalar<double>;
  const double h = step_size;
  if (lambda_out.empty()) {
    util::stop("step_adjoint: needs at least one output adjoint");
  }
  // The recording hands the whole state buffer to the slice below, and `size` is
  // what resize() set -- so a state of another width is checked here rather than
  // in the two callers above that happen to check it.
  util::check_length(y.size(), size);

  auto whole_step = [&](auto& sys,
                        typename std::vector<scalar>::const_iterator x,
                        std::vector<scalar>& y_end) -> void {
    std::vector<scalar>& y0 = active.stage_start;
    y0.assign(x, x + static_cast<std::ptrdiff_t>(size));
    std::vector<std::vector<scalar>>& rate = active.stage_rates;
    rate.resize(6);
    for (std::vector<scalar>& r : rate) r.assign(size, scalar(0.0));
    std::vector<scalar>& stage = active.stage;
    stage.assign(size, scalar(0.0));
    // k1 is re-derived at this step's own start state, as `k1` says the run took
    // it. A row is what a replay's k1 stood in, so dropping it re-solves what the
    // replay was told; and a row loaded where the run took none is a choice the
    // run never made.
    bool k1_loaded = false;
    if constexpr (SolvesForValues<System>) {
      if (k1 != nullptr) {
        ode::derivs(sys, y0, rate[0], k1->time, k1->row, end_stage);
        k1_loaded = true;
      }
    }
    if (!k1_loaded) {
      ode::derivs(sys, y0, rate[0], k1 != nullptr ? k1->time : time);
    }
    ++recorded_rates;
    auto rates_at = [&](int i, const std::vector<scalar>& at,
                        std::vector<scalar>& into) -> void {
      evaluate_stage<last_stage>(sys, i, substeps != nullptr, [&] {
        if constexpr (SolvesForValues<System>) {
          ode::derivs(sys, at, into, stage_time(i, time, h),
                      std::as_const(solved), i - 1);
        } else {
          ode::derivs(sys, at, into, stage_time(i, time, h));
        }
      });
      ++recorded_rates;
    };
    if (substeps == nullptr) {
      for (int i = 1; i < 6; ++i) {
        stage_state(i, y0, rate, h, stage);
        rates_at(i, stage, rate[i]);
      }
      step_end(y0, rate, h, y_end);
    } else if constexpr (HasSubsystem<std::remove_cvref_t<decltype(sys)>>) {
      // The subsystem's inputs at the start, off the evaluation that just ran
      // there, as the run read them.
      std::vector<scalar> inputs;
      sys.subsystem_inputs(inputs);
      this->take_substepped_step(sys, time, h, y0, rate, y_end, *substeps,
                                 inputs, rates_at);
    } else {
      util::stop("Substepping needs a System with a subsystem");
    }
  };

  ode::state_and_parameter_adjoints(active, y, lambda_out, whole_step, lambda_in,
                                    parameter_adjoint);
}

// RKCK coefficients, from GSL
template <class System>
const double Step<System>::b21 = 1.0 / 5.0;
template <class System>
const double Step<System>::b3[] = { 3.0 / 40.0, 9.0 / 40.0 };
template <class System>
const double Step<System>::b4[] = { 0.3, -0.9, 1.2 };
template <class System>
const double Step<System>::b5[] = {
  -11.0 / 54.0, 2.5, -70.0 / 27.0, 35.0 / 27.0 };

template <class System>
const double Step<System>::b6[] = {
  1631.0 / 55296.0, 175.0 / 512.0, 575.0 / 13824.0,
  44275.0 / 110592.0, 253.0 / 4096.0 };

template <class System>
const double Step<System>::c1 = 37.0 / 378.0;
template <class System>
const double Step<System>::c3 = 250.0 / 621.0;
template <class System>
const double Step<System>::c4 = 125.0 / 594.0;
template <class System>
const double Step<System>::c6 = 512.0 / 1771.0;

template <class System>
const double Step<System>::ec[] = {
  0.0, 37.0 / 378.0 - 2825.0 / 27648.0, 0.0,
  250.0 / 621.0 - 18575.0 / 48384.0,
  125.0 / 594.0 - 13525.0 / 55296.0,
  -277.0 / 14336.0, 512.0 / 1771.0 - 0.25 };

}
}

#endif
