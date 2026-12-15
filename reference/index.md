# Package index

## Solving a system written in R

A right-hand side as an R function, with any of the four steppers.

- [`ode_solve()`](https://traitecoevo.github.io/odelia/reference/ode_solve.md)
  : Solve an ODE given as an R function, deSolve style
- [`ode_steady_state()`](https://traitecoevo.github.io/odelia/reference/ode_steady_state.md)
  : Equilibrium of an ODE given as an R function, and how it moves with
  the parameters
- [`ode_counts()`](https://traitecoevo.github.io/odelia/reference/ode_counts.md)
  : What a solve cost
- [`OdeSolver`](https://traitecoevo.github.io/odelia/reference/OdeSolver.md)
  : An ODE solver over an R right-hand side
- [`domain_error()`](https://traitecoevo.github.io/odelia/reference/domain_error.md)
  : Signal that a state is outside the model's domain

## Systems and solvers

Define an ODE system in C++ and advance it through time.

- [`LorenzSystem`](https://traitecoevo.github.io/odelia/reference/LorenzSystem.md)
  : Lorenz System R6 Class
- [`Lorenz_Solver`](https://traitecoevo.github.io/odelia/reference/Lorenz_Solver.md)
  : Lorenz Solver R6 Class

## Solver control

Tolerances and step-size settings for the adaptive stepper.

- [`OdeControl`](https://traitecoevo.github.io/odelia/reference/OdeControl.md)
  : OdeControl R6 Class

## Drivers

External, time-varying forcing variables.

- [`Drivers`](https://traitecoevo.github.io/odelia/reference/Drivers.md)
  : Drivers R6 Class

## Package and utilities

- [`odelia-package`](https://traitecoevo.github.io/odelia/reference/odelia-package.md)
  [`odelia`](https://traitecoevo.github.io/odelia/reference/odelia-package.md)
  : ODE Solver with Automatic Differentiation, in C++ Header Files
- [`odelia_load_dll()`](https://traitecoevo.github.io/odelia/reference/odelia_load_dll.md)
  : Load odelia shared library with configurable symbol visibility
