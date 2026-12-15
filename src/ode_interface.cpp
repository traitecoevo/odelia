/* Generic ODE interface for odelia package
 * 
 * This file provides generic functions that can be used with any ODE system.
 * It includes:
 * - Drivers: External forcing data (constant or time-varying)
 * - OdeControl: Solver settings and tolerances
 * - Generic Solver functions: Templated implementations that work with any System type
 * 
 * These functions are system-agnostic and can be used by any model
 * (Lorenz, Leaf Thermal, ATLAS, etc.)
 * 
 * System-specific interfaces (lorenz_interface.cpp, leaf_thermal_interface.cpp)
 * call these templated functions with their specific System types.
 */

#include <Rcpp.h>
#include <XAD/XAD.hpp>
#include <odelia/drivers.hpp>
#include <odelia/ode_control.hpp>
#include <odelia/ode_solver.hpp>
#include <odelia/rcpp_interface_helpers.hpp>

using namespace Rcpp;
using namespace odelia;

namespace odelia {
namespace solver {
template<typename T>
inline Rcpp::XPtr<ode::Solver<T>> get_solver(SEXP xp);
}  // namespace solver
}  // namespace odelia

//-------------------------------------------------------------------------
// OdeControl interface

// Helper to get OdeControl pointer
inline Rcpp::XPtr<ode::OdeControl> get_OdeControl(SEXP xp) {
  return Rcpp::XPtr<ode::OdeControl>(xp);
}

// [[Rcpp::export]]
SEXP OdeControl_new() {
  return Rcpp::XPtr<ode::OdeControl>(new ode::OdeControl(), true);
}

// [[Rcpp::export]]
Rcpp::List OdeControl_get_controls(SEXP control_xp) {
  auto ctrl = get_OdeControl(control_xp);
  return Rcpp::List::create(
    Rcpp::Named("tol_abs") = ctrl->tol_abs,
    Rcpp::Named("tol_rel") = ctrl->tol_rel,
    Rcpp::Named("a_y") = ctrl->a_y,
    Rcpp::Named("a_dydt") = ctrl->a_dydt,
    Rcpp::Named("step_size_min") = ctrl->step_size_min,
    Rcpp::Named("step_size_max") = ctrl->step_size_max,
    Rcpp::Named("step_size_initial") = ctrl->step_size_initial,
    Rcpp::Named("max_steps") = ctrl->max_steps == 0
        ? R_PosInf : static_cast<double>(ctrl->max_steps),
    Rcpp::Named("jacobian_max_age") = ctrl->jacobian_max_age == 0
        ? R_PosInf : static_cast<double>(ctrl->jacobian_max_age)
  );
}

// Inf is no limit (the control's 0); otherwise a whole number of at least 1
// that a double holds exactly, so the count it becomes is the one given.
// [[Rcpp::export]]
void OdeControl_set_max_steps(SEXP control_xp, double max_steps) {
  if (max_steps == R_PosInf) {
    get_OdeControl(control_xp)->max_steps = 0;
    return;
  }
  if (!(max_steps >= 1) || !(max_steps <= 9007199254740992.0) ||
      max_steps != std::floor(max_steps)) {
    Rcpp::stop("max_steps must be a whole number of at least 1 and at most "
               "2^53, or Inf for no limit");
  }
  get_OdeControl(control_xp)->max_steps = static_cast<std::size_t>(max_steps);
}

// [[Rcpp::export]]
double OdeControl_get_max_steps(SEXP control_xp) {
  const std::size_t n = get_OdeControl(control_xp)->max_steps;
  return n == 0 ? R_PosInf : static_cast<double>(n);
}

// Inf is no limit (the control's 0), as for max_steps.
// [[Rcpp::export]]
void OdeControl_set_jacobian_max_age(SEXP control_xp, double max_age) {
  if (max_age == R_PosInf) {
    get_OdeControl(control_xp)->jacobian_max_age = 0;
    return;
  }
  if (!(max_age >= 1) || !(max_age <= 9007199254740992.0) ||
      max_age != std::floor(max_age)) {
    Rcpp::stop("jacobian_max_age must be a whole number of at least 1 and at "
               "most 2^53, or Inf for no limit");
  }
  get_OdeControl(control_xp)->jacobian_max_age =
    static_cast<std::size_t>(max_age);
}

// [[Rcpp::export]]
double OdeControl_get_jacobian_max_age(SEXP control_xp) {
  const std::size_t n = get_OdeControl(control_xp)->jacobian_max_age;
  return n == 0 ? R_PosInf : static_cast<double>(n);
}

// [[Rcpp::export]]
void OdeControl_set_controls(SEXP control_xp,
                             double tol_abs, double tol_rel,
                             double a_y, double a_dydt,
                             double step_size_min, double step_size_max,
                             double step_size_initial) {
  auto ctrl = get_OdeControl(control_xp);
  ctrl->tol_abs = tol_abs;
  ctrl->tol_rel = tol_rel;
  ctrl->a_y = a_y;
  ctrl->a_dydt = a_dydt;
  ctrl->step_size_min = step_size_min;
  ctrl->step_size_max = step_size_max;
  ctrl->step_size_initial = step_size_initial;
}

// [[Rcpp::export]]
void OdeControl_set_tol_abs(SEXP control_xp, double tol_abs) {
  get_OdeControl(control_xp)->tol_abs = tol_abs;
}

// [[Rcpp::export]]
void OdeControl_set_tol_rel(SEXP control_xp, double tol_rel) {
  get_OdeControl(control_xp)->tol_rel = tol_rel;
}

// [[Rcpp::export]]
void OdeControl_set_a_y(SEXP control_xp, double a_y) {
  get_OdeControl(control_xp)->a_y = a_y;
}

// [[Rcpp::export]]
void OdeControl_set_a_dydt(SEXP control_xp, double a_dydt) {
  get_OdeControl(control_xp)->a_dydt = a_dydt;
}

// [[Rcpp::export]]
void OdeControl_set_step_size_min(SEXP control_xp, double step_size_min) {
  get_OdeControl(control_xp)->step_size_min = step_size_min;
}

// [[Rcpp::export]]
void OdeControl_set_step_size_max(SEXP control_xp, double step_size_max) {
  get_OdeControl(control_xp)->step_size_max = step_size_max;
}

// [[Rcpp::export]]
void OdeControl_set_step_size_initial(SEXP control_xp, double step_size_initial) {
  get_OdeControl(control_xp)->step_size_initial = step_size_initial;
}

// Which rule turns the error estimate into the next step: "hairer" (the
// default, rescale after every step) or "gsl" (the dead-band rule); see
// ode_control.hpp.
// [[Rcpp::export]]
void OdeControl_set_controller(SEXP control_xp, std::string controller) {
  ode::Controller c;
  if (controller == "gsl") {
    c = ode::Controller::gsl;
  } else if (controller == "hairer") {
    c = ode::Controller::hairer;
  } else {
    Rcpp::stop("Unknown controller '" + controller + "'. Use 'gsl' or 'hairer'.");
  }
  get_OdeControl(control_xp)->set_controller(c);
}

// [[Rcpp::export]]
std::string OdeControl_get_controller(SEXP control_xp) {
  return get_OdeControl(control_xp)->get_controller() == ode::Controller::hairer ? "hairer" : "gsl";
}

// [[Rcpp::export]]
void OdeControl_set_stabilisation(SEXP control_xp, double stabilisation) {
  if (!(stabilisation >= 0.0 && stabilisation < 0.2)) {
    Rcpp::stop("stabilisation must be in [0, 0.2)");
  }
  get_OdeControl(control_xp)->set_stabilisation(stabilisation);
}

// [[Rcpp::export]]
double OdeControl_get_stabilisation(SEXP control_xp) {
  return get_OdeControl(control_xp)->get_stabilisation();
}

//-------------------------------------------------------------------------
// Drivers interface

// [[Rcpp::export]]
SEXP Drivers_new() {
  Rcpp::XPtr<drivers::Drivers> ptr(new drivers::Drivers(), true);
  return ptr;
}

// [[Rcpp::export]]
void Drivers_set_constant(SEXP drivers_xp, std::string driver_name, double k) {
  auto drv = get_Drivers(drivers_xp);
  drv->set_constant(driver_name, k);
}

static drivers::Slopes driver_slopes(const std::string& slopes) {
  if (slopes == "natural") return drivers::Slopes::natural;
  if (slopes == "monotone") return drivers::Slopes::monotone;
  if (slopes == "linear") return drivers::Slopes::linear;
  Rcpp::stop("Unknown slopes '" + slopes +
             "'. Use 'natural', 'monotone' or 'linear'.");
}

static std::string driver_slopes_name(drivers::Slopes slopes) {
  switch (slopes) {
  case drivers::Slopes::monotone: return "monotone";
  case drivers::Slopes::linear: return "linear";
  default: return "natural";
  }
}

// [[Rcpp::export]]
void Drivers_set_variable(SEXP drivers_xp, std::string driver_name,
                          Rcpp::NumericVector x, Rcpp::NumericVector y,
                          std::string slopes = "natural") {
  auto drv = get_Drivers(drivers_xp);
  std::vector<double> x_vec(x.begin(), x.end());
  std::vector<double> y_vec(y.begin(), y.end());
  drv->set_variable(driver_name, x_vec, y_vec, driver_slopes(slopes));
}

// [[Rcpp::export]]
void Drivers_set_extrapolate(SEXP drivers_xp, std::string driver_name, bool extrapolate) {
  auto drv = get_Drivers(drivers_xp);
  drv->set_extrapolate(driver_name, extrapolate);
}

// [[Rcpp::export]]
double Drivers_evaluate(SEXP drivers_xp, std::string driver_name, double x) {
  auto drv = get_Drivers(drivers_xp);
  return drv->evaluate(driver_name, x);
}

// [[Rcpp::export]]
Rcpp::NumericVector Drivers_evaluate_range(SEXP drivers_xp, std::string driver_name,
                                           Rcpp::NumericVector x) {
  auto drv = get_Drivers(drivers_xp);
  std::vector<double> x_vec(x.begin(), x.end());
  std::vector<double> result = drv->evaluate_range(driver_name, x_vec);
  return Rcpp::wrap(result);
}

// [[Rcpp::export]]
Rcpp::NumericVector Drivers_deriv(SEXP drivers_xp, std::string driver_name,
                                  Rcpp::NumericVector x) {
  auto drv = get_Drivers(drivers_xp);
  Rcpp::NumericVector out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    out[i] = drv->deriv(driver_name, x[i]);
  }
  return out;
}

// [[Rcpp::export]]
double Drivers_integral(SEXP drivers_xp, std::string driver_name, double from,
                        double to) {
  return get_Drivers(drivers_xp)->integral(driver_name, from, to);
}

// What the driver was built from: list(value = ) for a constant, and
// list(x = , y = , slopes = , extrapolate = ) for a series.
// [[Rcpp::export]]
Rcpp::List Drivers_get_recipe(SEXP drivers_xp, std::string driver_name) {
  const drivers::Function* f =
    get_Drivers(drivers_xp)->get_function_ptr(driver_name);
  if (f == nullptr) {
    Rcpp::stop("No driver named '" + driver_name + "'");
  }
  if (f->is_constant()) {
    return Rcpp::List::create(Rcpp::Named("value") = f->get_y().front());
  }
  return Rcpp::List::create(Rcpp::Named("x") = f->get_x(),
                            Rcpp::Named("y") = f->get_y(),
                            Rcpp::Named("slopes") = driver_slopes_name(f->slopes()),
                            Rcpp::Named("extrapolate") = f->extrapolate());
}

// [[Rcpp::export]]
Rcpp::CharacterVector Drivers_get_names(SEXP drivers_xp) {
  auto drv = get_Drivers(drivers_xp);
  std::vector<std::string> names = drv->get_names();
  return Rcpp::wrap(names);
}

// [[Rcpp::export]]
void Drivers_clear(SEXP drivers_xp) {
  auto drv = get_Drivers(drivers_xp);
  drv->clear();
}
