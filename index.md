# odelia

odelia solves ordinary differential equations in compiled C++ and gives
the exact derivative of a solution with respect to its parameters and
initial conditions. It is for modellers who fit or optimise a model that
runs as a system of ODEs, and for package authors who want a solver to
compile into their own C++. It is the solver beneath the
[plant](https://github.com/traitecoevo/plant) forest model and part of
the [plant family](https://traitecoevo.github.io/overstorey/) of
packages.

## Why odelia, and not deSolve or CVODE

[deSolve](https://cran.r-project.org/package=deSolve) is the simplest
choice for a model written in R that needs only its solution, and
[CVODE](https://computing.llnl.gov/projects/sundials/cvode) suits a
large stiff system better, because its sparse linear solvers scale where
odelia’s dense Jacobian does not. odelia is the choice when you want:

- **the gradient of a run**, by automatic differentiation of your own
  rate code, with no sensitivity equations to derive: reverse mode gives
  the derivative of an output with respect to every parameter in one
  sweep, and forward mode gives sensitivities at every output time;
- **speed**: a model written in C++ solves about a hundred times faster
  than the same rates written in R under deSolve, and about fifteen
  times faster than `lsoda` with rates in R on a stiff problem;
- **a solver to build on**: C++ headers that compile without R, two
  explicit and two stiff adaptive steppers, time-varying drivers,
  located events, and substepping of a fast subsystem.

## Install

odelia compiles C++, so it needs a toolchain (Rtools on Windows, the
Xcode command-line tools on macOS).

``` r

remotes::install_github("traitecoevo/odelia")
```

## Quick start

A right-hand side written in R, as for
[`deSolve::ode()`](https://rdrr.io/pkg/deSolve/man/ode.html), runs on
odelia’s steppers with no C++:

``` r

library(odelia)
lv <- function(t, y, p) c(p[1] * y[1] - p[2] * y[1] * y[2],
                          p[2] * y[1] * y[2] - p[3] * y[2])
out <- ode_solve(lv, y0 = c(prey = 1, predator = 0.5),
                 times = seq(0, 30, by = 0.5), parms = c(1, 1, 0.5))
head(out)
```

Pass `method = "rodas"` for a stiff problem. The speed and the gradients
come from writing the model in C++.

## Where next

- [Getting
  started](https://traitecoevo.github.io/odelia/articles/odelia.html):
  the shipped Lorenz system, solved from R.
- [Your own model in
  C++](https://traitecoevo.github.io/odelia/articles/cpp.html): one file
  compiled with
  [`Rcpp::sourceCpp()`](https://rdrr.io/pkg/Rcpp/man/sourceCpp.html), or
  a package that links odelia.
- [Parameter
  fitting](https://traitecoevo.github.io/odelia/articles/parameter-fitting.html),
  then [Reverse
  mode](https://traitecoevo.github.io/odelia/articles/reverse-mode.html)
  and [Forward
  mode](https://traitecoevo.github.io/odelia/articles/forward-mode.html):
  gradients of a run.
- [Methods and
  references](https://traitecoevo.github.io/odelia/articles/methods.html):
  the steppers, error control, event location and substepping, with
  their sources.

Cite odelia with `citation("odelia")`. To ask a question or contribute,
see the family [contributing
guide](https://github.com/traitecoevo/plant-meta/blob/main/CONTRIBUTING.md);
contributions are made under the [contributor licence
agreement](https://traitecoevo.github.io/odelia/CLA.md). odelia is
released under the
[AGPL-3](https://traitecoevo.github.io/odelia/LICENSE.md), and the
vendored [XAD](https://github.com/auto-differentiation/xad) library
keeps its own licence.
