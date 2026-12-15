# R6 wrappers for the leaf-thermal system and its solver. The drivers and the
# solver control are odelia's own classes: build them with Drivers$new() and
# OdeControl$new(), set them as for any odelia model, and pass them to
# LeafThermalSystem$new() and LeafThermalSolver$new().

LeafThermalSolver <- R6::R6Class(
  "LeafThermalSolver",
  public = list(
    ptr = NULL,
    initialize = function(System_xp, control_xp, drivers_xp, method = "rkck") {
      self$ptr <- LeafSolver_new(System_xp, control_xp, drivers_xp, method)
    },
    time = function() {
      LeafSolver_time(self$ptr)
    },
    state = function() {
      LeafSolver_state(self$ptr)
    },
    set_state = function(y, time) {
      LeafSolver_set_state(self$ptr, y, time)
      invisible(self)
    },
    times = function() {
      LeafSolver_times(self$ptr)
    },
    advance_adaptive = function(times) {
      LeafSolver_advance_adaptive(self$ptr, times)
      invisible(self)
    },
    advance_fixed = function(times) {
      LeafSolver_advance_fixed(self$ptr, times)
      invisible(self)
    },
    advance_euler = function(times) {
      LeafSolver_advance_euler(self$ptr, times)
      invisible(self)
    },
    step = function() {
      LeafSolver_step(self$ptr)
      invisible(self)
    },
    reset = function() {
      LeafSolver_reset(self$ptr)
      invisible(self)
    },
    # The solver steps its own copy of the system, taken when it was built;
    # these read and set that copy's parameters.
    pars = function() {
      LeafSolver_params(self$ptr)
    },
    set_params = function(params) {
      LeafSolver_set_params(self$ptr, params)
      invisible(self)
    },
    collect = function(value) {
    if (missing(value)) {
      LeafSolver_get_collect(self$ptr)
    } else {
      LeafSolver_set_collect(self$ptr, value)
    }
    },
    history_size = function() {
      LeafSolver_get_history_size(self$ptr)
    },
    history_step = function(i) {
      LeafSolver_get_history_step(self$ptr, i)
    },
    history = function() {
      LeafSolver_get_history(self$ptr)|> dplyr::bind_rows() |> dplyr::as_tibble() |> tibble::remove_rownames()
    },
    # The calibration target $loss_and_gradient() is scored against: the
    # schedule it replays (normally a reference run's $times()), the observed
    # states, and the rows of `schedule` they were observed at.
    set_target = function(schedule, target, obs_indices) {
      private$target <- list(schedule = as.numeric(schedule),
                             target = as.matrix(target),
                             obs_indices = as.integer(obs_indices))
      invisible(self)
    },
    # Least-squares loss and its exact gradient: d(loss)/d(params), then
    # d(loss)/d(initial_state), for whichever were given. `mode` is "reverse"
    # or "forward"; NULL is forward under "rodas" and reverse otherwise.
    loss_and_gradient = function(initial_state = NULL, params = NULL,
                                 mode = NULL) {
      if (is.null(private$target)) {
        stop("Must call set_target() before loss_and_gradient()")
      }
      mode <- if (is.null(mode)) "" else match.arg(mode, c("reverse", "forward"))
      t <- private$target
      LeafSolver_loss_and_gradient(self$ptr, t$schedule, t$target,
                                   t$obs_indices, initial_state, params, mode)
    }
 ),
 private = list(
   target = NULL
 )
)

LeafThermalSystem <- R6::R6Class(
  "LeafThermalSystem",
  public = list(
    ptr = NULL,
    initialize = function(pars, drivers) {
      # create the C++ LeafThermalSystem object
      self$ptr <- LeafThermalSystem_new(pars, drivers$ptr)
    },
    pars = function() {
      LeafThermalSystem_pars(self$ptr)
    },
    initialize_drivers = function(drivers) {
      LeafThermalSystem_initialize_drivers(self$ptr, drivers$ptr)
      invisible(self)
    },
    # The reset point: the state reset() returns to, and the start a fit replays from.
    set_initial_state = function(y, t0 = 0.0) {
      LeafThermalSystem_set_initial_state(self$ptr, y, t0)
      invisible(self)
    },
    set_state = function(y, time) {
      LeafThermalSystem_set_state(self$ptr, y, time)
      invisible(self)
    },
    state = function() {
      LeafThermalSystem_state(self$ptr)
    },
    rates = function() {
      LeafThermalSystem_rates(self$ptr)
    },
    get_current_drivers = function() {
      LeafThermalSystem_get_current_drivers(self$ptr)
    }
  )
)
