# Forward Model from a System of Ordinary Differential Equations

Each calibration parameter is a named entry of the `theta` matrix
supplied by the IES driver. `param_names` declares which columns the
model consumes and in what order. For each realisation the template
integrates \$\$\frac{d\mathbf{y}}{dt} = f(t, \mathbf{y}, \theta)\$\$
from `times[1]` with initial state `y0` – itself possibly a function of
`theta` – and applies `observe()` to the state trajectory to produce a
length-`n_obs` numeric vector.

## Usage

``` r
ode_forward_model(
  derivs,
  y0,
  times,
  param_names = character(0),
  observe = NULL,
  solver = c("rk4", "desolve"),
  n_steps = 10L,
  desolve_method = "lsoda",
  n_obs = NA_integer_,
  drivers = NULL,
  on_failure = c("na", "stop"),
  ...
)
```

## Arguments

- derivs:

  Function `function(t, y, theta) -> dydt`, or
  `function(t, y, theta, u) -> dydt` when `drivers` is supplied. The ODE
  right hand side; returns a numeric vector the same length as the state
  `y`. `theta` is the named parameter vector for one realisation and `u`
  the named vector of driver values at time `t`.

- y0:

  Numeric vector, or `function(theta) -> numeric`. The initial state at
  `times[1]`. A function form lets the initial condition depend on
  calibrated parameters.

- times:

  Numeric vector of strictly increasing observation times, length at
  least two. The first entry is the initial time; the trajectory is
  recorded at every entry.

- param_names:

  Character vector of the parameter columns the model consumes from
  `theta`, in order. Empty (default) disables the column check and
  passes `theta` rows through verbatim.

- observe:

  Function `function(traj, theta) -> obs`. Maps the
  `length(times) x n_state` trajectory matrix to a length-`n_obs`
  observation vector. Default reads state variable one at every time
  after the first.

- solver:

  Character. `"rk4"` (default, self-contained) or `"desolve"` (delegates
  to [`deSolve::ode()`](https://rdrr.io/pkg/deSolve/man/ode.html)).

- n_steps:

  Integer. Fixed RK4 sub-steps between successive observation times
  (default `10L`). Ignored for `solver = "desolve"`. Larger values trade
  speed for integration accuracy.

- desolve_method:

  Character. The
  [`deSolve::ode()`](https://rdrr.io/pkg/deSolve/man/ode.html) method
  when `solver = "desolve"` (default `"lsoda"`). Ignored for `"rk4"`.

- n_obs:

  Integer or `NA`. Known observation dimensionality. `NA` (default)
  infers it from the first successful realisation.

- drivers:

  A data frame or matrix of driver series, or `NULL` (default, no
  drivers). It holds a numeric `time` column, strictly increasing and
  covering `times[1]` to `times[length(times)]`, and one or more further
  named numeric columns, one per driver. Values between grid points are
  interpolated linearly; outside the grid the end values are held
  constant.

- on_failure:

  Character. `"na"` (default) records a failed realisation as an `NA`
  row, warning when the argument was left at its default; `"stop"` stops
  on the first failure with an error naming the parameter vector and the
  solver's message. See Details.

- ...:

  Further policy arguments forwarded to
  [`pesto_forward_model()`](https://max578.github.io/PESTO/reference/pesto_forward_model.md)
  (for example `parallel`, `n_cores`, `fidelity`, `label`).

## Value

A
[`pesto_forward_model()`](https://max578.github.io/PESTO/reference/pesto_forward_model.md)
S7 object whose forward map integrates the ODE system. Pass it to
[`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md)
as `forward_model`, evaluate it directly with
[`pesto_evaluate()`](https://max578.github.io/PESTO/reference/pesto_evaluate.md),
or bundle several across fidelity levels with
[`pesto_multifidelity_model()`](https://max578.github.io/PESTO/reference/pesto_multifidelity_model.md).

## Details

Wraps a user-supplied ODE right-hand side in a typed
[`pesto_forward_model()`](https://max578.github.io/PESTO/reference/pesto_forward_model.md)
whose forward map integrates the system over a fixed time grid and reads
the observation vector off the resulting state trajectory. This is the
generic `differential_equations` template that
[`crop_growth_forward_model()`](https://max578.github.io/PESTO/reference/crop_growth_forward_model.md)
and
[`seir_forward_model()`](https://max578.github.io/PESTO/reference/seir_forward_model.md)
specialise; use it directly for any compartmental or mechanistic ODE.

The derivative function `derivs` has signature
`function(t, y, theta) -> dydt`, returning a numeric vector the same
length as the state `y`. The initial state `y0` may be a plain numeric
vector (shared across realisations) or a function
`function(theta) -> y0` when the starting condition is itself calibrated
(for example an unknown initial inoculum). The observation map `observe`
has signature `function(traj, theta) -> obs`, where `traj` is an
`length(times) x length(y0)` matrix of states at each integration time
(column order matching `y0`); the default reads the first state variable
at every time after the first.

Time-varying inputs (weather, irrigation, a management schedule) enter
through `drivers`, a table with a numeric `time` column and one named
column per driver. When `drivers` is supplied, `derivs` takes a fourth
argument, `function(t, y, theta, u) -> dydt`, where `u` is the named
numeric vector of driver values at time `t`, interpolated linearly
between the grid points of `drivers`. Both solvers see the same
interpolant. Outside the grid the first and last values are held
constant; this matters for `deSolve`, which can evaluate the right-hand
side slightly beyond the last time. The RK4 solver is most accurate when
its sub-steps fall on the driver grid (for a daily grid and observations
every ten days, the default `n_steps = 10L` does this), because the
interpolant has a kink at every grid point.

Two integrators are available. The default `solver = "rk4"` is a
self-contained classical fourth-order Runge-Kutta with `n_steps` fixed
sub-steps between successive observation times – no external dependency,
deterministic, and adequate for the smooth non-stiff systems these
templates target. `solver = "desolve"` delegates to
[`deSolve::ode()`](https://rdrr.io/pkg/deSolve/man/ode.html) (an
optional `Suggests` dependency) with method `desolve_method`, which
brings adaptive step control and stiff solvers (`"lsoda"`, the default,
switches between non-stiff and stiff automatically).

A realisation fails when its integration errors, when the state or the
observation becomes non-finite, or when `deSolve` stops before the last
time. With `on_failure = "stop"` the first failure stops the evaluation
with an error naming the realisation, its parameter vector and the
solver's message; in a calibration, one failing member therefore ends
the run. With `on_failure = "na"` the realisation becomes an `NA` row,
which the calibration drivers drop from the update and count in the
`n_failures` of their result. Left at its default, `"na"` also warns
once per evaluation that had a failure, naming the first one; set
`on_failure = "na"` explicitly to drop failures without the warning.
This holds on every evaluation path: serial, a `map_fn`, and forked
workers under `parallel = "multicore"`. Warnings raised during a
successful `deSolve` run, by the solver or by `derivs`, reach the
caller.

## References

Soetaert, K., Petzoldt, T. & Setzer, R. W. (2010). Solving differential
equations in R: package deSolve. *Journal of Statistical Software*,
33(9), 1–25.
[doi:10.18637/jss.v033.i09](https://doi.org/10.18637/jss.v033.i09)

## See also

[`crop_growth_forward_model()`](https://max578.github.io/PESTO/reference/crop_growth_forward_model.md)
and
[`seir_forward_model()`](https://max578.github.io/PESTO/reference/seir_forward_model.md)
for ready-made specialisations;
[`pesto_forward_model()`](https://max578.github.io/PESTO/reference/pesto_forward_model.md)
for the contract;
[`pesto_ies_callback()`](https://max578.github.io/PESTO/reference/pesto_ies_callback.md)
for the IES driver.

## Examples

``` r
# Exponential decay dy/dt = -k y, observed at five times. Calibrate k.
fm <- ode_forward_model(
  derivs      = function(t, y, theta) -theta[["k"]] * y,
  y0          = c(y = 1),
  times       = seq(0, 4, by = 1),
  param_names = "k"
)
theta <- matrix(c(0.5, 1.0), ncol = 1L, dimnames = list(NULL, "k"))
pesto_evaluate(fm, theta)
#>           [,1]      [,2]      [,3]       [,4]
#> [1,] 0.6065307 0.3678795 0.2231302 0.13533530
#> [2,] 0.3678798 0.1353355 0.0497872 0.01831571
#> attr(,"n_failures")
#> [1] 0
#> attr(,"fail_idx")
#> integer(0)

# The same decay driven by a daily temperature series: the rate scales
# with temperature, interpolated linearly between days.
weather <- data.frame(time = 0:4, temp = c(10, 14, 18, 16, 12))
fm_driven <- ode_forward_model(
  derivs      = function(t, y, theta, u) {
    -theta[["k"]] * u[["temp"]] / 20 * y
  },
  y0          = c(y = 1),
  times       = seq(0, 4, by = 1),
  param_names = "k",
  drivers     = weather
)
pesto_evaluate(fm_driven, theta)
#>           [,1]      [,2]      [,3]       [,4]
#> [1,] 0.7408182 0.4965853 0.3246525 0.22877873
#> [2,] 0.5488117 0.2465971 0.1053993 0.05233975
#> attr(,"n_failures")
#> [1] 0
#> attr(,"fail_idx")
#> integer(0)
```
