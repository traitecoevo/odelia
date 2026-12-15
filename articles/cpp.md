# Your own model in C++

A model whose rates are written in C++ solves about a hundred times
faster than the same rates written in R (the Lorenz system takes 1 ms
against 25-60 ms under `deSolve`), and only a model written in C++ can
be differentiated, because the derivatives come from running its rate
code on odelia’s automatic-differentiation scalar types. This article
shows the two ways to write one: a single file compiled with
[`Rcpp::sourceCpp()`](https://rdrr.io/pkg/Rcpp/man/sourceCpp.html), for
a model of your own, and a package that links odelia, for a model others
will install. The code below is not run when this page is built.

## A System and its solver

A System is a class templated on its scalar type that holds parameters
and state and knows its rates. The solver drives it:

``` cpp
// [[Rcpp::plugins(cpp20)]]   (or CXX_STD = CXX20 in a package's Makevars)
#include <odelia/ode_solver.hpp>
#include <examples/lorenz_system.hpp>   // the shipped example System

LorenzSystem<double> system(10.0, 28.0, 8.0 / 3.0);
odelia::ode::Solver<LorenzSystem<double>> s(system, odelia::ode::OdeControl());
s.advance_adaptive({0.0, 10.0});
std::vector<double> y = s.state();
```

A gradient needs the run to be recorded, so the solver is asked to keep
its record before the run starts. A sweep over that record then gives
the derivative of the output wanted with respect to every parameter:

``` cpp
odelia::ode::Solver<LorenzSystem<double>> r(system, odelia::ode::OdeControl());
r.set_keep_states(true);                       // before the run
r.advance_adaptive({0.0, 10.0});
auto lambda = odelia::ode::adjoint_batch::one({1.0, 0.0, 0.0});   // d x(10)
odelia::ode::adjoint_batch dp(1, 3);            // one per output, zeroed
r.sweep_adjoint(lambda, dp);                   // dp[0][j] = d x(10) / d parameter j
```

`inst/include/examples/lorenz_system.hpp` is the template for a System
of your own, with its members marked by which contract they serve; the
article [Building your own
model](https://traitecoevo.github.io/odelia/articles/leaf-thermal.md)
walks through one with external drivers.

## Your own model in one file

A package is the shape for a model that others will install. For a model
of your own, one file compiled with
[`Rcpp::sourceCpp()`](https://rdrr.io/pkg/Rcpp/man/sourceCpp.html) is
enough: the System class, then the `[[Rcpp::export]]` functions that
build a `Solver` on it and return what R wants. The shipped
[`examples/consumer_resource/consumer_resource.cpp`](https://github.com/traitecoevo/odelia/blob/master/inst/examples/consumer_resource/consumer_resource.cpp)
is that file for a consumer-resource model (a consumer taking up a
resource with a saturating response, the resource regrowing
logistically), with three exports: a solver, a solve, and forward-mode
sensitivities. Copy it and replace the rates.

Load `odelia` first: the compiled tape runtime lives in odelia’s
library, and loading the package makes it visible to the file you
compile. The flags are the ones the package itself is built with, and
`PKG_LIBS` links the file against odelia’s library, which Windows needs
and the other platforms tolerate:

``` r

library(odelia)
Sys.setenv(PKG_CPPFLAGS = paste0(
  "-I", shQuote(system.file("include", package = "odelia")),
  " -DXAD_NO_THREADLOCAL -DXAD_USE_STRONG_INLINE"),
  PKG_LIBS = shQuote(odelia_load_dll()))
Rcpp::sourceCpp(system.file("examples/consumer_resource/consumer_resource.cpp",
                            package = "odelia"))

p <- c(a = 1, h = 0.5, q = 0.5, m = 0.4, r = 1, K = 1)
s <- consumer_resource_solver(p, y0 = c(N = 0.5, R = 0.5), method = "rodas")
consumer_resource_solve(s, times = seq(0, 40, by = 5))   # N and R at each time
consumer_resource_sensitivities(s, times = c(0, 20, 40),  # and d(N, R)/d(a, ..., K, N0, R0)
                                parameters = 0:5, initial = 0:1)
```

Two habits worth keeping when you write the rates: call `exp(x)` and the
other scalar functions unqualified, after `using std::exp;`, so that the
AD scalar’s overloads are found (`std::exp(x)` would not find them); and
carry a quantity that must stay positive, or a state whose components
differ by orders of magnitude, as its logarithm, so that the stepper
cannot cross zero and the tolerances mean the same for every component.
The website articles [Reverse
mode](https://traitecoevo.github.io/odelia/articles/reverse-mode.md) and
[Forward
mode](https://traitecoevo.github.io/odelia/articles/forward-mode.md)
compile their examples the same way, without `PKG_LIBS`, which Linux and
macOS do not need.

## Linking from another package

A package that uses the headers adds `odelia` to `LinkingTo` and
`Imports`, compiles as C++20 with
`-DXAD_NO_THREADLOCAL -DXAD_USE_STRONG_INLINE`, and on Windows links
against odelia’s DLL.
[ARCHITECTURE.md](https://github.com/traitecoevo/odelia/blob/master/ARCHITECTURE.md)
explains how the compiled XAD `Tape` symbols are resolved on each
platform, what the package must do, and the invariants that must not be
broken. The [leaf-thermal
article](https://traitecoevo.github.io/odelia/articles/leaf-thermal.md)
builds a System with external drivers, its Rcpp interface and its R6
wrappers.

## Vocabulary

`odelia` is organised around a few core abstractions:

- **System** — your ODE model. A C++ class that holds parameters and
  state and knows how to compute its rates (right-hand side) `dy/dt`.
  Templated on its scalar type so it works with both `double` and AD
  types.
- **Stepper** — the numerical integration scheme (Cash-Karp RK4(5),
  Dormand-Prince 5(4), RODAS4(3) or ROS34PW2; see [Methods and
  references](https://traitecoevo.github.io/odelia/articles/methods.md))
  that takes one step of the system, estimating the error to choose the
  next step size.
- **Solver** — `Solver<System>` in C++ drives the stepper forward over a
  requested set of times, applying step-size control, and sweeps a
  recorded run backward for its gradient. In R, `Lorenz_Solver` wraps
  that for the shipped system and `OdeSolver` steps a right-hand side
  written in R.
- **Drivers** — external, time-varying forcing variables (e.g. air
  temperature) that the system queries during integration. Supplied as
  time series and read as a cubic Hermite spline or piecewise-linearly.
- **Control** (`OdeControl`) — the solver’s tuning knobs: absolute and
  relative tolerances, state/derivative scaling, minimum/maximum/initial
  step sizes, the step-size rule, and the most steps an interval may
  take (`max_steps`).
- **Recording** — what a run keeps when asked (`set_keep_states`): one
  row per accepted step with its time, step size, state, and whatever
  the step solved for inside a stage. A sweep reads it; a replay
  reproduces the run from it.
- **Sweep** — the backward pass over a recording (`sweep_adjoint`). It
  starts from the derivative wanted of the final state, one **adjoint**
  per output, and returns one **row** of derivatives per output against
  the parameters and the initial state; `adjoint_batch` is the batch.
- **Insertion** — a scheduled growth of the state vector mid-run. The
  sweep transposes the System’s own widening map across it.
- **Supplied derivative** — a value put on the tape with rows obtained
  by other means (`supply_derivatives`, `implicit_value`), for a
  quantity a submodel solved for by iteration.
