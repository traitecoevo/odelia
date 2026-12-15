# Methods and references

This article says what odelia computes when it takes a step: which
integration methods it offers, how it decides whether a step is accurate
enough and how long the next one should be, how it finds the time at
which an event happens, and how it steps a fast subsystem inside the
steps of the rest. It gives the published source of each method, so that
a paper using odelia can cite them. The derivatives of a run are covered
in their own articles, [Reverse
mode](https://traitecoevo.github.io/odelia/articles/reverse-mode.md) and
[Forward
mode](https://traitecoevo.github.io/odelia/articles/forward-mode.md),
and the code these paragraphs describe lives in `inst/include/odelia/`,
whose headers state each rule beside the code that applies it.

The solver began inside the plant forest model ([Falster et al.
2016](#ref-Falster-2016)), written by Rich FitzJohn, and odelia carries
it as a library of its own.

## The steppers

odelia has four adaptive steppers, each an embedded pair that gives a
step’s solution and an estimate of its error from the same stages. Two
are explicit Runge-Kutta pairs, for problems that are not stiff, and two
are linearly implicit Rosenbrock methods for problems that are.

| Name in R | Method | Order of the solution (of the estimate) | Jacobian | Dense output | Reverse sweep | Forward pass |
|----|----|----|----|----|----|----|
| `"rkck"` | Cash-Karp ([Cash and Karp 1990](#ref-Cash-1990)) | 5 (4) | none | cubic Hermite | yes | yes |
| `"dopri"` | Dormand-Prince ([Dormand and Prince 1980](#ref-Dormand-1980)) | 5 (4) | none | its own, of order 4 | yes | yes |
| `"rodas"` | RODAS4(3) ([Hairer and Wanner 1996, sec. IV.7](#ref-Hairer-1996)) | 4 (3) | at every step | cubic Hermite | no | yes |
| `"ros34pw2"` | ROS34PW2 ([Rang and Angermann 2005](#ref-Rang-2005)) | 3 (2) | kept across steps | cubic Hermite | no | no |

Cash-Karp is the default of the C++ `Solver`, and Dormand-Prince is the
default of
[`ode_solve()`](https://traitecoevo.github.io/odelia/reference/ode_solve.md),
because its continuous extension reads the solution between the ends of
a step to the method’s own accuracy ([Hairer et al.
1993](#ref-Hairer-1993)); Dormand-Prince is also the pair behind
`deSolve`’s `ode45` ([Soetaert et al. 2010](#ref-Soetaert-2010)). Under
the other three steppers the solution between the ends of a step is the
cubic Hermite interpolant through the end values and their derivatives,
one order short of Dormand-Prince’s.

RODAS4(3) takes six stages, each one evaluation of the right-hand side
and one solve against the matrix $`W = (h\gamma)^{-1} I - J`$, which is
factored once per step; there is no Newton iteration and so no
convergence to control. It is L-stable and stiffly accurate, and its
coefficients and stage formulation are those of Hairer’s `rodas.f`.
ROS34PW2 is a Rosenbrock-W method: its order conditions, and its error
estimate’s, hold whatever matrix stands in place of $`J`$, so it forms
$`J`$ at the start of one step and keeps it for the steps that follow.
It forms a new one where a step it serves from a later point is
rejected, or where the old one has served `jacobian_max_age` steps (20
by default). $`W`$ is formed and factored afresh at every step, at that
step’s size. This makes ROS34PW2 the cheaper of the two where $`J`$
costs many evaluations of the right-hand side and the tolerance is
loose. On Robertson’s chemical kinetics at a relative tolerance of
$`10^{-2}`$ it formed 5 Jacobians where RODAS formed 36, whereas at
tight tolerances it takes more steps than RODAS, being of lower order.

Both implicit steppers take $`J`$ from the System’s own `ode_jacobian()`
when it has one, and otherwise by forward-mode automatic differentiation
of the System’s rates. A right-hand side written in R gives $`J`$
through `jacfunc` in
[`ode_solve()`](https://traitecoevo.github.io/odelia/reference/ode_solve.md)
(`jac` in `OdeSolver`), or by forward differences. The time derivative
of the rates is a finite difference, which a System declared autonomous
is not asked for. RODAS keeps both across a retry of the same step at a
smaller size, since the point they belong to has not moved, and ROS34PW2
keeps them across a retry only where they were formed at that point.

## Error control

After each attempt the solver compares the stepper’s error estimate
$`e_i`$ for each component $`i`$ of the state with an allowed level

``` math
D_i = \mathrm{tol\_rel}\,\bigl(a_y\,|y_i| + a_{dydt}\,h\,|y_i'|\bigr) + \mathrm{tol\_abs},
```

multiplied, where a System supplies them, by a scale of its own for each
component (`tolerance_scales`), and forms the ratios
$`r_i = |e_i| / D_i`$. How those ratios become a decision depends on the
controller, of which odelia has two.

The default, `"hairer"`, is the rule of Hairer’s `dopri5.f` ([Hairer et
al. 1993](#ref-Hairer-1993)). It reads the error as the root mean square
$`r = \sqrt{\tfrac1n \sum_i r_i^2}`$ and accepts the step when
$`r \le 1`$. After an accepted step the next is

``` math
h_\text{new} = h \cdot \min\Bigl(5,\ \max\bigl(0.2,\ 0.9\, r^{-(1/q - 0.75\beta)}\, r_\text{prev}^{\beta}\bigr)\Bigr),
```

where $`q`$ is the order the stepper reports to the controller (5 for
the explicit pairs, 4 for RODAS and 3 for ROS34PW2), $`r_\text{prev}`$
is the ratio of the previous accepted step, and $`\beta`$ is the
stabilisation, 0.04 by default. The factor in $`r_\text{prev}`$ is a
proportional-integral controller ([Gustafsson
1991](#ref-Gustafsson-1991)). It damps the growth of the step while the
error is rising, which keeps an explicit stepper off its stability
limit, where the step would otherwise grow until the stages cancel. The
step after a rejection is not allowed to grow. A rejected step shrinks
by $`\max(0.2,\ 0.9\, r^{-1/q})`$, which is slightly harder than
`dopri5.f` shrinks it, and the two rules agree when $`\beta = 0`$.
Because the norm averages over components, a large state whose error
sits in a few components meets a looser bound on each of those
components than the same tolerance gives under the maximum norm, so such
a caller should tighten its tolerance.

The alternative, `"gsl"`, is the standard control of the GNU Scientific
Library. It reads the error as the largest ratio, $`r = \max_i r_i`$. It
rejects the step and shrinks it by $`\max(0.2,\ 0.9\, r^{-1/q})`$ when
$`r > 1.1`$, grows it by
$`\min\bigl(5,\ \max(1,\ 0.9\, r^{-1/(q+1)})\bigr)`$ when $`r < 0.5`$,
and leaves it unchanged in between. That band in the middle means a step
near its edge is repeated unchanged and rejected, and a step inside it
never grows, so this rule takes more steps and rejects more of them than
the default.

Three bounds hold under either rule. A step that the tolerance would
shrink below `step_size_min` is taken at that size and accepted, so a
problem too stiff for an explicit stepper slows to a crawl rather than
failing, and `max_steps` caps the number of steps one interval may take,
which is what bounds the cost of a crawl. No step grows beyond
`step_size_max`. An error estimate that is not finite, or a state the
System refuses through `ode_state_valid()` or a domain error
([`domain_error()`](https://traitecoevo.github.io/odelia/reference/domain_error.md)
from R), is treated differently from an inaccurate one: the step is
rejected and shrunk by a factor of five, and where it is already at the
floor the solve stops with an error rather than keep the state.

The defaults of an `OdeControl` are a relative and absolute tolerance of
$`10^{-8}`$, $`a_y = 1`$ and $`a_{dydt} = 0`$, steps between $`10^{-8}`$
and 10 starting from $`10^{-6}`$, no limit on the number of steps, and
the `"hairer"` rule with $`\beta = 0.04`$.
[`ode_solve()`](https://traitecoevo.github.io/odelia/reference/ode_solve.md)
sets its own tolerances, $`10^{-6}`$ for both, and caps the step at the
span of `times`.

## Locating events

An event is the time at which a function $`g(t, y)`$ of the solution
changes sign, and `advance_until()` (on `OdeSolver` in R, and on
`Solver` in C++) steps until it finds one or reaches a given time. After
each step the solver compares the sign of $`g`$ at the end of the step
with the sign it had where the call started. When the sign has changed,
the crossing is located on the step’s dense output by Algorithm 748
([Alefeld et al. 1995](#ref-Alefeld-1995)), a bracketing search that
evaluates $`g`$ on the interpolant and so makes no evaluations of the
right-hand side, to a tolerance in time that the caller gives. The
solver then takes the crossing step back, restoring the controller’s
memory and the System and dropping the step’s recorded row, and steps
forward to the located time. The state left at the event is therefore
one the solver integrated to its own tolerance, under every stepper, and
it is identical to the state a run would hold that took the same steps
and then asked to land on that time.

Because a crossing is detected only by a change of sign between the ends
of a step, a function that crosses zero and crosses back within one step
is not seen. `step_size_max` is the bound on how short-lived a crossing
can be and still be found.

## Substepping a fast subsystem

Some models have a part that changes much faster than the rest and is
driven by it, such as a soil water store fed by rainfall and drained by
uptake through roots whose own state changes slowly. Under a single step
size the fast part forces short steps on everything. A System can
declare such a part as a subsystem (the `HasSubsystem` concept in
`ode_interface.hpp`), and an explicit step then integrates the subsystem
in substeps of its own while the rest of the state takes one step, which
is a multirate scheme in the sense of Gear and Wells
([1984](#ref-Gear-1984)). The implicit steppers do not substep.

The subsystem’s rates depend on inputs from the rest of the System,
which are computed only at the step’s stages, so the step takes the
inputs along a line in time and integrates the subsystem twice. A
predictor integrates it under the inputs extrapolated along their slope
from the step before, and the stages of the rest read the predictor at
their own times. A corrector then integrates it under the line from the
inputs at the start of the step to those computed at its last stage, and
the corrector’s end is the step’s. Both integrations use the same
explicit stepper, controlled at a relative tolerance of $`10^{-9}`$ by
default, with substeps that land on every stage time and on every time
at which the subsystem’s forcing changes.

The error the step reports on the subsystem, its coupling error, is the
larger of two quantities: the gap between the ends of the predictor and
the corrector, weighed by 1/6, and the defect of the inputs at the
stages against the corrector’s line. The weight follows from inputs that
curve as $`u_0 + u' t + u'' t^2/2`$. Over a step of size $`h`$ they miss
the corrector’s line by $`h^3 u''/12`$ summed over the step, and miss
the predictor’s extrapolation, along a backward difference over a
previous step of the same size, by $`5 h^3 u''/12`$ the other way, so
the gap is six times the corrector’s own miss. The coupling error falls
with the square or cube of the step, where the stepper’s own error falls
with the fifth power, so a step whose size the coupling error sets is
adjusted as if by a method of order 3, with a stabilisation of at least
0.04.

A step substeps where it spans a time at which the subsystem’s forcing
changes, and otherwise, unless the control forbids it, where it is past
the explicit stepper’s stability limit on the subsystem or follows a
step whose size the stepper’s error on the subsystem set. The coupling
error is the error of the corrector exactly when the inputs do not
depend on the subsystem’s own state. When they do, as uptake from a
store does, it can understate the error of the subsystem the step keeps
by two or three times, so a System with strong coupling should tighten
its subsystem’s tolerance through `tolerance_scales`.

Holding such inputs on a line in time also leaves the subsystem’s
response to its own state outside the substeps, and where that response
is fast it limits the step for stability, however small the substeps
are. A System can close the loop by handing over more inputs than its
subsystem has components: with each input, the subsystem’s state where
the input was read and the input’s slope in that state. Its
`subsystem_rates` then takes the input at the substep’s own state, to
first order, as $`u + \partial u / \partial w \, (w - w_\text{read})`$,
and the substeps integrate the fast response themselves. The extra
inputs travel along the same lines in time as the rest. The slope must
be the System’s true one, because the coupling error does not detect a
wrong slope and a long step then keeps a biased solution. The step reads
the extra inputs only at its first and last evaluations and, where it
substeps, at its stage at $`t + h`$: at its other stages the subsystem’s
state is where the inputs were read, so the slope multiplies zero. A
System whose slopes are costly to compute can declare
`set_extra_inputs_read`, which the step sets false around those stages,
and give them as zero there.

## Drivers

A driver is an external quantity that varies in time, such as air
temperature, given as a series of points and read by the System at any
time a stage asks for. Between the points it is read as a cubic Hermite
spline with natural slopes, as a monotone cubic whose slopes are limited
by the method of Fritsch and Carlson ([1980](#ref-Fritsch-1980)) so that
a read never overshoots the two points around it, or as straight lines.
Each form has an exact integral and derivative. A straight-line driver
has a kink at every point, so it suits a series whose points the solve
lands on as the ends of steps; a kink inside a step costs the stepper
its order.

## Derivatives

odelia differentiates a run by automatic differentiation ([Griewank and
Walther 2008](#ref-Griewank-2008)) through the vendored XAD library
(<https://github.com/auto-differentiation/xad>), applied to the same
templated rate code that the run used. Reverse mode records the run and
sweeps it backward, and so gives the derivative of one output with
respect to every parameter and initial condition at once; it runs under
the explicit steppers. Forward mode walks the recorded steps again
carrying a few directions, which is cheaper for a few parameters and
many outputs, and it also runs under RODAS. In both, the step sizes are
those the run took, so the derivative is that of the numerical solution
as it was computed. The [Reverse
mode](https://traitecoevo.github.io/odelia/articles/reverse-mode.md) and
[Forward
mode](https://traitecoevo.github.io/odelia/articles/forward-mode.md)
articles describe both.

## Choosing among odelia, deSolve and CVODE

`deSolve` ([Soetaert et al. 2010](#ref-Soetaert-2010)) solves a model
written in R with a wide range of methods, including the multistep
`lsoda`, and it is the simplest choice where only the solution is
needed. CVODE, in SUNDIALS ([Hindmarsh et al.
2005](#ref-Hindmarsh-2005)), uses variable-order backward
differentiation formulas with sparse and iterative linear solvers, which
suit a large stiff system better than odelia’s dense Jacobian does.
odelia is the choice where the derivative of a run is wanted from the
code that computes it, where a model is written in C++ for speed and
compiled into a package of its own, or where a model needs located
events, time-varying drivers or a substepped fast subsystem.

## References

Alefeld, G. E., F. A. Potra, and Yixun Shi. 1995. “Algorithm 748:
Enclosing Zeros of Continuous Functions.” *ACM Transactions on
Mathematical Software* 21 (3): 327–44.
<https://doi.org/10.1145/210089.210111>.

Cash, J. R., and Alan H. Karp. 1990. “A Variable Order Runge-Kutta
Method for Initial Value Problems with Rapidly Varying Right-Hand
Sides.” *ACM Transactions on Mathematical Software* 16 (3): 201–22.
<https://doi.org/10.1145/79505.79507>.

Dormand, J. R., and P. J. Prince. 1980. “A Family of Embedded
Runge-Kutta Formulae.” *Journal of Computational and Applied
Mathematics* 6 (1): 19–26.
<https://doi.org/10.1016/0771-050x(80)90013-3>.

Falster, Daniel S., Richard G. FitzJohn, Åke Brännström, Ulf Dieckmann,
and Mark Westoby. 2016. “Plant: A Package for Modelling Forest Trait
Ecology and Evolution.” *Methods in Ecology and Evolution* 7 (2):
136–46. <https://doi.org/10.1111/2041-210X.12525>.

Fritsch, F. N., and R. E. Carlson. 1980. “Monotone Piecewise Cubic
Interpolation.” *SIAM Journal on Numerical Analysis* 17 (2): 238–46.
<https://doi.org/10.1137/0717021>.

Gear, C. W., and D. R. Wells. 1984. “Multirate Linear Multistep
Methods.” *BIT* 24 (4): 484–502. <https://doi.org/10.1007/bf01934907>.

Griewank, Andreas, and Andrea Walther. 2008. *Evaluating Derivatives*.
Society for Industrial; Applied Mathematics.
<https://doi.org/10.1137/1.9780898717761>.

Gustafsson, Kjell. 1991. “Control Theoretic Techniques for Stepsize
Selection in Explicit Runge-Kutta Methods.” *ACM Transactions on
Mathematical Software* 17 (4): 533–54.
<https://doi.org/10.1145/210232.210242>.

Hairer, Ernst, Syvert P. Nørsett, and Gerhard Wanner. 1993. *Solving
Ordinary Differential Equations I*. Springer Series in Computational
Mathematics. Springer Berlin Heidelberg.
<https://doi.org/10.1007/978-3-540-78862-1>.

Hairer, Ernst, and Gerhard Wanner. 1996. *Solving Ordinary Differential
Equations II*. Springer Series in Computational Mathematics. Springer
Berlin Heidelberg. <https://doi.org/10.1007/978-3-642-05221-7>.

Hindmarsh, Alan C., Peter N. Brown, Keith E. Grant, et al. 2005.
“SUNDIALS: Suite of Nonlinear and Differential/Algebraic Equation
Solvers.” *ACM Transactions on Mathematical Software* 31 (3): 363–96.
<https://doi.org/10.1145/1089014.1089020>.

Rang, J., and L. Angermann. 2005. “New Rosenbrock W-Methods of Order 3
for Partial Differential Algebraic Equations of Index 1.” *BIT Numerical
Mathematics* 45 (4): 761–87.
<https://doi.org/10.1007/s10543-005-0035-y>.

Soetaert, Karline, Thomas Petzoldt, and R. Woodrow Setzer. 2010.
“Solving Differential Equations in R: Package deSolve.” *Journal of
Statistical Software* 33 (9). <https://doi.org/10.18637/jss.v033.i09>.
