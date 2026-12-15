#' OdeControl R6 Class
#' 
#' @description R6 wrapper for ODE solver control settings
#' @field ptr External pointer to the underlying C++ OdeControl object.
#' @param tol_abs Absolute tolerance.
#' @param tol_rel Relative tolerance.
#' @param a_y State scaling coefficient.
#' @param a_dydt Derivative scaling coefficient.
#' @param step_size_min Minimum allowed step size.
#' @param step_size_max Maximum allowed step size.
#' @param step_size_initial Initial step size.
#' @param max_steps The most accepted steps one interval of an adaptive
#'   advance may take (an interval between two requested times, or one event
#'   search), or `Inf`, the default, for no limit. A step the tolerance would
#'   shrink below `step_size_min` is taken at the floor and accepted, so a
#'   problem too stiff for an explicit stepper crawls rather than failing;
#'   this bounds its cost, and the error names the count and where the solve
#'   had reached.
#' @param jacobian_max_age The most steps one Jacobian may serve under the
#'   Rosenbrock-W stepper (`method = "ros34pw2"`), or `Inf` for no limit; the
#'   default is 20. That stepper forms a new Jacobian sooner where a step
#'   from a later point than the one it was formed at is rejected, and 1
#'   forms one at every step. RODAS forms one at every step
#'   whatever this says.
#' @param controller Which rule turns the error estimate into the next step:
#'   `"hairer"` (the default; the error in the RMS norm over components,
#'   accept at 1 and rescale after every step, as Hairer's codes and
#'   `deSolve` do, damped by the previous step's error as `dopri5.f` is and
#'   `deSolve`'s `rk` is not; see `set_stabilisation()`) or `"gsl"` (the
#'   worst component's error, accept below 1.1, grow only below 0.5,
#'   otherwise keep the step). `"gsl"` rejects many more attempts;
#'   `"hairer"`'s RMS norm bounds each component more loosely when the state
#'   is large and the error sits in a few components.
#' @export
OdeControl <- R6::R6Class(
  "OdeControl",
  public = list(
    ptr = NULL,

    #' @description Initialize an `OdeControl` instance.
    initialize = function() {
      self$ptr <- OdeControl_new()
    },

    #' @description Get current solver control settings.
    get_controls = function() {
      OdeControl_get_controls(self$ptr)
    },

    #' @description Set all solver control settings at once.
    set_controls = function(tol_abs, tol_rel,
                            a_y, a_dydt,
                            step_size_min, step_size_max,
                            step_size_initial) {
      OdeControl_set_controls(self$ptr,
                              tol_abs, tol_rel,
                              a_y, a_dydt,
                              step_size_min, step_size_max,
                              step_size_initial)
      invisible(self)
    },

    #' @description Set absolute tolerance.
    set_tol_abs = function(tol_abs) {
      OdeControl_set_tol_abs(self$ptr, tol_abs)
      invisible(self)
    },

    #' @description Set relative tolerance.
    set_tol_rel = function(tol_rel) {
      OdeControl_set_tol_rel(self$ptr, tol_rel)
      invisible(self)
    },

    #' @description Set state scaling coefficient.
    set_a_y = function(a_y) {
      OdeControl_set_a_y(self$ptr, a_y)
      invisible(self)
    },

    #' @description Set derivative scaling coefficient.
    set_a_dydt = function(a_dydt) {
      OdeControl_set_a_dydt(self$ptr, a_dydt)
      invisible(self)
    },

    #' @description Set minimum step size.
    set_step_size_min = function(step_size_min) {
      OdeControl_set_step_size_min(self$ptr, step_size_min)
      invisible(self)
    },

    #' @description Set maximum step size.
    set_step_size_max = function(step_size_max) {
      OdeControl_set_step_size_max(self$ptr, step_size_max)
      invisible(self)
    },

    #' @description Set the step-size rule, `"gsl"` or `"hairer"`.
    set_controller = function(controller) {
      OdeControl_set_controller(self$ptr, controller)
      invisible(self)
    },

    #' @description The step-size rule in force.
    get_controller = function() {
      OdeControl_get_controller(self$ptr)
    },

    #' @description Set the `"hairer"` rule's stabilisation, `beta` in
    #'   `dopri5.f`: 0.04 (the default) damps step growth while the error is
    #'   rising, which keeps an explicit stepper off its stability limit; 0 is
    #'   the classical rule, which takes fewer steps on smooth problems.
    #' @param stabilisation A number in `[0, 0.2)`.
    set_stabilisation = function(stabilisation) {
      OdeControl_set_stabilisation(self$ptr, stabilisation)
      invisible(self)
    },

    #' @description The `"hairer"` rule's stabilisation in force.
    get_stabilisation = function() {
      OdeControl_get_stabilisation(self$ptr)
    },

    #' @description Set initial step size.
    set_step_size_initial = function(step_size_initial) {
      OdeControl_set_step_size_initial(self$ptr, step_size_initial)
      invisible(self)
    },

    #' @description Set the most steps an interval may take, or `Inf`.
    set_max_steps = function(max_steps) {
      OdeControl_set_max_steps(self$ptr, as.numeric(max_steps))
      invisible(self)
    },

    #' @description The most steps an interval may take; `Inf` for no limit.
    get_max_steps = function() {
      OdeControl_get_max_steps(self$ptr)
    },

    #' @description Set the most steps one Jacobian may serve under
    #'   `"ros34pw2"`, or `Inf`.
    set_jacobian_max_age = function(jacobian_max_age) {
      OdeControl_set_jacobian_max_age(self$ptr, as.numeric(jacobian_max_age))
      invisible(self)
    },

    #' @description The most steps one Jacobian may serve under
    #'   `"ros34pw2"`; `Inf` for no limit.
    get_jacobian_max_age = function() {
      OdeControl_get_jacobian_max_age(self$ptr)
    }
  )
)

#' Drivers R6 Class
#' 
#' @description R6 wrapper for external forcing data (drivers)
#' @field ptr External pointer to the underlying C++ Drivers object.
#' @param name Driver variable name.
#' @param value Constant driver value.
#' @param x Numeric vector of input coordinates (e.g., time).
#' @param y Numeric vector of values corresponding to `x`.
#' @param extrapolate Logical flag controlling extrapolation beyond data range.
#' @param slopes How a variable driver is read between its points: `"natural"`
#'   (natural cubic spline, the default), `"monotone"` (Fritsch-Carlson cubic,
#'   never leaving the two values bracketing a span) or `"linear"` (straight
#'   lines). Beyond the points, when extrapolating, the cubics extend the end
#'   span's line and `"linear"` holds the end values, as `approx(rule = 2)` does.
#'   A linear driver has a kink at every point, so a solve that reads it should
#'   stop at the points.
#' @param from,to Bounds of an integral.
#' @export
Drivers <- R6::R6Class(
  "Drivers",
  public = list(
    ptr = NULL,

    #' @description Initialize a `Drivers` instance.
    initialize = function() {
      self$ptr <- Drivers_new()
    },

    #' @description Set a constant driver value.
    set_constant = function(name, value) {
      Drivers_set_constant(self$ptr, name, value)
      invisible(self)
    },

    #' @description Set a variable driver from paired vectors.
    set_variable = function(name, x, y, slopes = "natural") {
      Drivers_set_variable(self$ptr, name, x, y, slopes)
      invisible(self)
    },

    #' @description Configure extrapolation behavior for a driver.
    set_extrapolate = function(name, extrapolate) {
      Drivers_set_extrapolate(self$ptr, name, extrapolate)
      invisible(self)
    },

    #' @description Evaluate a driver at one input value.
    evaluate = function(name, x) {
      Drivers_evaluate(self$ptr, name, x)
    },

    #' @description Evaluate a driver over a vector of input values.
    evaluate_range = function(name, x) {
      Drivers_evaluate_range(self$ptr, name, x)
    },

    #' @description The derivative of a driver at each input value. A linear
    #'   driver's is taken from the right of a point, is zero beyond the points,
    #'   and refuses an input outside them unless extrapolating.
    deriv = function(name, x) {
      Drivers_deriv(self$ptr, name, x)
    },

    #' @description The exact integral of a driver from `from` to `to`.
    integral = function(name, from, to) {
      Drivers_integral(self$ptr, name, from, to)
    },

    #' @description What a driver was built from: `list(value = )` for a
    #'   constant, `list(x = , y = , slopes = , extrapolate = )` for a series.
    #'   Passing these back to `set_constant()`, or to `set_variable()` and
    #'   `set_extrapolate()`, rebuilds it exactly.
    get_recipe = function(name) {
      Drivers_get_recipe(self$ptr, name)
    },

    #' @description Return names of configured drivers.
    get_names = function() {
      Drivers_get_names(self$ptr)
    },

    #' @description Remove all configured drivers.
    clear = function() {
      Drivers_clear(self$ptr)
      invisible(self)
    }
  )
)
