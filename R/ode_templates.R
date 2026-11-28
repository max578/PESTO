# ode_templates.R -- Ready-to-use ODE / compartmental forward-model
# templates for the `differential_equations` model structure.
#
# PESTO's IES machinery calibrates any `function(theta) -> obs` forward
# model (see [pesto_forward_model()]). A very common forward model in the
# environmental, epidemiological, and crop sciences is a small system of
# ordinary differential equations integrated forward in time, with the
# observation vector read off the state trajectory at a set of times.
# This file supplies that machinery as drop-in templates -- the ODE
# analogue of the `apsimx` callback adapter -- so a caller writes only
# the derivative function (or picks a named template) and gets back a
# typed [pesto_forward_model()] that plugs straight into
# [pesto_ies_callback()], a [pesto_multifidelity_model()] stack, and the
# manifest emitter.
#
# Integration is by a self-contained fixed-step RK4 by default (no new
# hard dependency); a `solver = "desolve"` path delegates to the `deSolve`
# package (a Suggests-guarded optional dependency) for stiff systems and
# adaptive step control. References inline in the roxygen blocks.

#' Forward Model from a System of Ordinary Differential Equations
#'
#' Wraps a user-supplied ODE right-hand side in a typed
#' [pesto_forward_model()] whose forward map integrates the system over a
#' fixed time grid and reads the observation vector off the resulting
#' state trajectory. This is the generic `differential_equations`
#' template that [crop_growth_forward_model()] and
#' [seir_forward_model()] specialise; use it directly for any
#' compartmental or mechanistic ODE.
#'
#' @description
#' Each calibration parameter is a named entry of the `theta` matrix
#' supplied by the IES driver. `param_names` declares which columns the
#' model consumes and in what order. For each realisation the template
#' integrates
#' \deqn{\frac{d\mathbf{y}}{dt} = f(t, \mathbf{y}, \theta)}
#' from `times[1]` with initial state `y0` -- itself possibly a function
#' of `theta` -- and applies `observe()` to the state trajectory to
#' produce a length-`n_obs` numeric vector.
#'
#' @details
#' The derivative function `derivs` has signature
#' `function(t, y, theta) -> dydt`, returning a numeric vector the same
#' length as the state `y`. The initial state `y0` may be a plain numeric
#' vector (shared across realisations) or a function
#' `function(theta) -> y0` when the starting condition is itself
#' calibrated (for example an unknown initial inoculum). The observation
#' map `observe` has signature `function(traj, theta) -> obs`, where
#' `traj` is an `length(times) x length(y0)` matrix of states at each
#' integration time (column order matching `y0`); the default reads the
#' first state variable at every time after the first.
#'
#' Time-varying inputs (weather, irrigation, a management schedule) enter
#' through `drivers`, a table with a numeric `time` column and one named
#' column per driver. When `drivers` is supplied, `derivs` takes a fourth
#' argument, `function(t, y, theta, u) -> dydt`, where `u` is the named
#' numeric vector of driver values at time `t`, interpolated linearly
#' between the grid points of `drivers`. Both solvers see the same
#' interpolant. Outside the grid the first and last values are held
#' constant; this matters for `deSolve`, which can evaluate the right-hand
#' side slightly beyond the last time. The RK4 solver is most accurate
#' when its sub-steps fall on the driver grid (for a daily grid and
#' observations every ten days, the default `n_steps = 10L` does this),
#' because the interpolant has a kink at every grid point.
#'
#' Two integrators are available. The default `solver = "rk4"` is a
#' self-contained classical fourth-order Runge-Kutta with `n_steps`
#' fixed sub-steps between successive observation times -- no external
#' dependency, deterministic, and adequate for the smooth non-stiff
#' systems these templates target. `solver = "desolve"` delegates to
#' `deSolve::ode()` (an optional `Suggests` dependency) with method
#' `desolve_method`, which brings adaptive step control and stiff solvers
#' (`"lsoda"`, the default, switches between non-stiff and stiff
#' automatically).
#'
#' A realisation fails when its integration errors, when the state or the
#' observation becomes non-finite, or when `deSolve` stops before the last
#' time. With `on_failure = "stop"` the first failure stops the evaluation
#' with an error naming the realisation, its parameter vector and the
#' solver's message; in a calibration, one failing member therefore ends
#' the run. With `on_failure = "na"` the realisation becomes an `NA` row,
#' which the calibration drivers drop from the update and count in the
#' `n_failures` of their result. Left at its default, `"na"` also warns
#' once per evaluation that had a failure, naming the first one; set
#' `on_failure = "na"` explicitly to drop failures without the warning.
#' This holds on every evaluation path: serial, a `map_fn`, and forked
#' workers under `parallel = "multicore"`. Warnings raised during a
#' successful `deSolve` run, by the solver or by `derivs`, reach the
#' caller.
#'
#' @param derivs Function `function(t, y, theta) -> dydt`, or
#'   `function(t, y, theta, u) -> dydt` when `drivers` is supplied. The
#'   ODE right hand side; returns a numeric vector the same length as the
#'   state `y`. `theta` is the named parameter vector for one realisation
#'   and `u` the named vector of driver values at time `t`.
#' @param y0 Numeric vector, or `function(theta) -> numeric`. The initial
#'   state at `times[1]`. A function form lets the initial condition
#'   depend on calibrated parameters.
#' @param times Numeric vector of strictly increasing observation times,
#'   length at least two. The first entry is the initial time; the
#'   trajectory is recorded at every entry.
#' @param param_names Character vector of the parameter columns the model
#'   consumes from `theta`, in order. Empty (default) disables the column
#'   check and passes `theta` rows through verbatim.
#' @param observe Function `function(traj, theta) -> obs`. Maps the
#'   `length(times) x n_state` trajectory matrix to a length-`n_obs`
#'   observation vector. Default reads state variable one at every time
#'   after the first.
#' @param solver Character. `"rk4"` (default, self-contained) or
#'   `"desolve"` (delegates to `deSolve::ode()`).
#' @param n_steps Integer. Fixed RK4 sub-steps between successive
#'   observation times (default `10L`). Ignored for `solver = "desolve"`.
#'   Larger values trade speed for integration accuracy.
#' @param desolve_method Character. The `deSolve::ode()` method when
#'   `solver = "desolve"` (default `"lsoda"`). Ignored for `"rk4"`.
#' @param n_obs Integer or `NA`. Known observation dimensionality. `NA`
#'   (default) infers it from the first successful realisation.
#' @param drivers A data frame or matrix of driver series, or `NULL`
#'   (default, no drivers). It holds a numeric `time` column, strictly
#'   increasing and covering `times[1]` to `times[length(times)]`, and one
#'   or more further named numeric columns, one per driver. Values between
#'   grid points are interpolated linearly; outside the grid the end values
#'   are held constant.
#' @param on_failure Character. `"na"` (default) records a failed
#'   realisation as an `NA` row, warning when the argument was left at its
#'   default; `"stop"` stops on the first failure with an error naming the
#'   parameter vector and the solver's message. See Details.
#' @param ... Further policy arguments forwarded to
#'   [pesto_forward_model()] (for example `parallel`, `n_cores`,
#'   `fidelity`, `label`).
#'
#' @return A [pesto_forward_model()] S7 object whose forward map
#'   integrates the ODE system. Pass it to [pesto_ies_callback()] as
#'   `forward_model`, evaluate it directly with [pesto_evaluate()], or
#'   bundle several across fidelity levels with
#'   [pesto_multifidelity_model()].
#' @references
#' Soetaert, K., Petzoldt, T. & Setzer, R. W. (2010). Solving
#' differential equations in R: package deSolve. *Journal of Statistical
#' Software*, 33(9), 1--25. \doi{10.18637/jss.v033.i09}
#' @seealso [crop_growth_forward_model()] and [seir_forward_model()] for
#'   ready-made specialisations; [pesto_forward_model()] for the contract;
#'   [pesto_ies_callback()] for the IES driver.
#' @examples
#' # Exponential decay dy/dt = -k y, observed at five times. Calibrate k.
#' fm <- ode_forward_model(
#'   derivs      = function(t, y, theta) -theta[["k"]] * y,
#'   y0          = c(y = 1),
#'   times       = seq(0, 4, by = 1),
#'   param_names = "k"
#' )
#' theta <- matrix(c(0.5, 1.0), ncol = 1L, dimnames = list(NULL, "k"))
#' pesto_evaluate(fm, theta)
#'
#' # The same decay driven by a daily temperature series: the rate scales
#' # with temperature, interpolated linearly between days.
#' weather <- data.frame(time = 0:4, temp = c(10, 14, 18, 16, 12))
#' fm_driven <- ode_forward_model(
#'   derivs      = function(t, y, theta, u) {
#'     -theta[["k"]] * u[["temp"]] / 20 * y
#'   },
#'   y0          = c(y = 1),
#'   times       = seq(0, 4, by = 1),
#'   param_names = "k",
#'   drivers     = weather
#' )
#' pesto_evaluate(fm_driven, theta)
#' @export
ode_forward_model <- function(derivs,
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
                              ...) {
  warn_on_failure <- missing(on_failure)
  solver <- match.arg(solver)
  on_failure <- match.arg(on_failure)
  .ode_build(
    derivs = derivs, y0 = y0, times = times, param_names = param_names,
    observe = observe, solver = solver, n_steps = n_steps,
    desolve_method = desolve_method, n_obs = n_obs, drivers = drivers,
    on_failure = on_failure, warn_on_failure = warn_on_failure, ...
  )
}


# Internal: the builder behind every ODE template -------------------------

#' Build the ODE forward model shared by the exported templates
#'
#' `theta_check(theta_i)` returns `NULL` for a realisation inside the
#' template's parameter domain and a sentence naming the offending
#' parameters otherwise. `theta_map(theta_i)` maps the calibrated vector to
#' the one the equations use (for example `exp` on a log scale). Both are
#' optional.
#'
#' @noRd
#' @keywords internal
.ode_build <- function(derivs,
                       y0,
                       times,
                       param_names,
                       observe,
                       solver,
                       n_steps,
                       desolve_method,
                       n_obs,
                       drivers,
                       on_failure,
                       warn_on_failure,
                       theta_check = NULL,
                       theta_map = NULL,
                       ...) {
  .check_ode_inputs(derivs, y0, times, observe, n_steps, solver)

  times       <- as.numeric(times)
  param_names <- as.character(param_names)
  n_steps     <- as.integer(n_steps)
  if (is.null(observe)) observe <- .ode_default_observe

  # Driver series: bind the interpolant into a three-argument right-hand
  # side, so both integrators see one signature.
  rhs <- derivs
  if (!is.null(drivers)) {
    interp <- .ode_driver_interpolator(.check_ode_drivers(drivers, times))
    .check_driven_derivs(derivs)
    rhs <- function(t, y, theta) derivs(t, y, theta, interp(t))
  }

  # Build the per-realisation forward map -------------------------------
  # The closure checks the parameter domain, resolves the initial state
  # (constant or theta-dependent), integrates with the chosen solver and
  # applies the observation map. A failure either stops here, with the
  # parameter vector in the message, or becomes an NA row whose cause
  # travels with the result as the attribute "failure_reasons".
  fn <- function(theta) {
    if (!is.matrix(theta)) theta <- as.matrix(theta)
    nreal   <- nrow(theta)
    rows    <- vector("list", nreal)
    reasons <- rep(NA_character_, nreal)
    for (i in seq_len(nreal)) {
      theta_i <- .ode_named_theta(theta[i, , drop = FALSE], param_names)
      outside <- if (is.null(theta_check)) NULL else theta_check(theta_i)
      if (!is.null(outside)) {
        if (on_failure == "stop") .ode_stop_domain(i, nreal, theta_i, outside)
        reasons[i] <- outside
        next
      }
      p_i <- if (is.null(theta_map)) theta_i else theta_map(theta_i)
      result <- tryCatch({
        y0_i <- if (is.function(y0)) as.numeric(y0(p_i)) else as.numeric(y0)
        traj <- .ode_integrate(rhs, y0_i, times, p_i, solver, n_steps,
                               desolve_method)
        obs  <- as.numeric(observe(traj, p_i))
        if (length(obs) == 0L) {
          stop("the observation map returned no values.", call. = FALSE)
        }
        if (!all(is.finite(obs))) {
          stop(sprintf(
            "the observation map returned a non-finite value (%d in all).",
            sum(!is.finite(obs))
          ), call. = FALSE)
        }
        obs
      }, error = function(e) .ode_failure(i, nreal, theta_i, e))
      if (!inherits(result, "pesto_ode_failure")) {
        rows[[i]] <- result
        next
      }
      if (on_failure == "stop") stop(result$condition)
      reasons[i] <- result$reason
    }
    out <- .ode_bind_rows(rows, nreal, n_obs, reasons)
    attr(out, "failure_reasons") <- reasons
    out
  }

  pesto_forward_model(fn = fn, n_obs = n_obs, param_names = param_names,
                      on_failure = on_failure,
                      warn_on_failure = warn_on_failure && on_failure == "na",
                      ...)
}


#' Crop-Growth Forward Model (Logistic / Expolinear Biomass)
#'
#' A ready-to-use [ode_forward_model()] specialisation for the canonical
#' single-state crop biomass-accumulation curve. Above-ground biomass
#' \eqn{B} follows a logistic growth law
#' \deqn{\frac{dB}{dt} = r\,B\left(1 - \frac{B}{B_{\max}}\right),}
#' the standard sigmoid description of a crop's dry-matter accumulation
#' over a season: an early near-exponential phase at relative growth rate
#' \eqn{r}, decelerating to a canopy- and resource-limited ceiling
#' \eqn{B_{\max}} (Goudriaan & Monteith 1990). The calibration
#' parameters are the relative growth rate `r`, the asymptotic biomass
#' `b_max`, and the initial biomass `b0`.
#'
#' @details
#' The forward map integrates the logistic ODE across `times` and returns
#' the modelled biomass at every time after the first -- exactly the
#' shape a destructive-harvest or remote-sensing biomass series takes, so
#' the returned object calibrates directly against an observed
#' biomass-over-time vector through [pesto_ies_callback()]. The
#' single-state logistic form is deliberately the simplest defensible
#' crop-growth template; richer multi-organ partitioning models compose
#' through the same [ode_forward_model()] entry point by supplying a
#' vector-valued `derivs`.
#'
#' @param times Numeric vector of strictly increasing observation times
#'   (for example thermal-time or days-after-sowing), length at least
#'   two. The first entry is the initial time; biomass is reported at
#'   every later entry.
#' @param solver Character. `"rk4"` (default) or `"desolve"`, as in
#'   [ode_forward_model()].
#' @param n_steps Integer. Fixed RK4 sub-steps between observation times
#'   (default `10L`).
#' @param on_failure Character. `"na"` (default) or `"stop"`, as in
#'   [ode_forward_model()]: left at its default, a failed realisation
#'   becomes an `NA` row and the evaluation warns once.
#' @param ... Further policy arguments forwarded to
#'   [pesto_forward_model()] via [ode_forward_model()] (for example
#'   `parallel`, `fidelity`).
#'
#' @return A [pesto_forward_model()] S7 object with `param_names`
#'   `c("r", "b_max", "b0")` and `n_obs = length(times) - 1L`.
#' @references
#' Goudriaan, J. & Monteith, J. L. (1990). A mathematical function for
#' crop growth based on light interception and leaf area expansion.
#' *Annals of Botany*, 66(6), 695--701.
#' @seealso [ode_forward_model()] for the generic builder;
#'   [seir_forward_model()] for the compartmental epidemic template;
#'   [pesto_ies_callback()] for calibration.
#' @examples
#' # Simulate a biomass series at a known parameter, then recover it.
#' times <- seq(0, 120, by = 15)
#' fm <- crop_growth_forward_model(times = times)
#' truth <- matrix(c(0.06, 1400, 20), nrow = 1L,
#'                 dimnames = list(NULL, c("r", "b_max", "b0")))
#' biomass <- as.numeric(pesto_evaluate(fm, truth))
#' round(biomass)
#' @export
crop_growth_forward_model <- function(times,
                                      solver = c("rk4", "desolve"),
                                      n_steps = 10L,
                                      on_failure = c("na", "stop"),
                                      ...) {
  warn_on_failure <- missing(on_failure)
  solver     <- match.arg(solver)
  on_failure <- match.arg(on_failure)
  times      <- as.numeric(times)

  # Logistic dry-matter accumulation. b_max is guarded away from zero so a
  # boundary-hugging realisation cannot divide by zero mid-integration.
  derivs <- function(t, y, theta) {
    b_max <- max(theta[["b_max"]], .Machine$double.eps)
    theta[["r"]] * y * (1 - y / b_max)
  }

  # on_failure is passed on only when it was set, so that the builder
  # still sees its default and warns.
  args <- list(
    derivs      = derivs,
    y0          = function(theta) c(B = theta[["b0"]]),
    times       = times,
    param_names = c("r", "b_max", "b0"),
    observe     = .ode_default_observe,
    solver      = solver,
    n_steps     = as.integer(n_steps),
    n_obs       = length(times) - 1L
  )
  if (!warn_on_failure) args$on_failure <- on_failure
  do.call(ode_forward_model, c(args, list(...)))
}


#' Weather-Driven Leaf-Area and Biomass Forward Model
#'
#' A two-state crop template driven by daily weather, beside the
#' single-state [crop_growth_forward_model()]. Leaf area index \eqn{L}
#' and above-ground biomass \eqn{W} follow
#' \deqn{\frac{dL}{dt} = c_1 f_T L M - c_2 f_T L^2 - c_3 s(I) L,}
#' \deqn{\frac{dW}{dt} = d_1 R \left(1 - e^{-0.5 L}\right) M - d_2 q(T) W,}
#' where \eqn{T} is the mean air temperature, \eqn{R} the incident solar
#' radiation and \eqn{M} a soil-moisture index between 0 and 1, all three
#' supplied as drivers, and \eqn{I} is the temperature sum accumulated
#' from `times[1]`, \eqn{dI/dt = g(T)}. Leaves expand at a temperature-
#' and moisture-limited rate with a self-shading ceiling and senesce once
#' the temperature sum passes a threshold; biomass grows with the
#' radiation intercepted by the canopy (Beer's law with an extinction
#' coefficient of 0.5) and loses a temperature-dependent
#' maintenance fraction.
#'
#' @details
#' The calibration parameters are `c1` (leaf expansion rate, per day),
#' `c2` (self-shading, per day per unit leaf area), `c3` (senescence rate,
#' per day), `d1` (radiation-use efficiency, biomass per unit intercepted
#' radiation), `d2` (maintenance respiration rate, per day, at the
#' reference temperature of `q_resp`) and the starting values `l0` and
#' `w0`.
#'
#' The four response functions each take one number and return one
#' number. Their defaults are:
#' * `f_temp`, the cardinal-temperature beta function of Yan & Hunt (1999)
#'   with minimum 0, optimum 25 and maximum 35 degrees C:
#'   \eqn{f_T = \frac{35 - T}{10} \left(\frac{T}{25}\right)^{2.5}} on
#'   \eqn{0 < T < 35}, and 0 outside. It lies between 0 and 1.
#' * `s_switch`, a logistic switch on the temperature sum,
#'   \eqn{s(I) = 1 / (1 + e^{-(I - 1100) / 80})}, so senescence starts
#'   near 1100 degree-days.
#' * `q_resp`, a Q10 response, \eqn{q(T) = 2^{(T - 20) / 10}}.
#' * `g_rate`, the thermal-time rate above a base of 0 degrees C,
#'   \eqn{g(T) = \max(T, 0)}.
#'
#' Supply a function to any of them to replace the default; it is called
#' with the driver value at the current time.
#'
#' The forward map returns \eqn{L} at every time after the first,
#' followed by \eqn{W} at the same times, so `n_obs` is
#' `2 * (length(times) - 1)`. Units follow the drivers: with `radn` in MJ
#' per square metre per day and `d1` in grams per MJ, \eqn{W} is in grams
#' per square metre.
#'
#' All seven parameters must be non-negative. On the natural scale
#' (`scale = "natural"`, the default) a realisation with a negative
#' parameter is refused with an error of class `pesto_domain_error` that
#' names the parameter; it is not integrated. The ensemble smoother does
#' not respect bounds, so an update can move a member below zero. With
#' `scale = "log"` the calibrated vector holds the logarithms of the seven
#' parameters, named `log_c1`, `log_c2`, `log_c3`, `log_d1`, `log_d2`,
#' `log_l0` and `log_w0`: the prior ensemble, the posterior ensemble and
#' any parameter matrix passed to [pesto_evaluate()] then hold logarithms
#' under those names, and every member maps to a valid parameter vector.
#' Error messages show the values the calibration holds, so on the log
#' scale they show the logarithms under their `log_` names. On the natural
#' scale the names are `c1` to `w0`.
#'
#' The starting values are weakly identified by leaf-area and biomass data
#' at the noise levels studied for this template (standard deviation 0.1
#' for leaf area index and 10 grams per square metre for biomass, 15
#' observations of each over a 150-day season). In 20 simulated data sets
#' on the natural scale, the median relative error of the posterior mean
#' of `w0` was 0.149, against 0.155 for the prior mean alone, so the data
#' added almost nothing; `l0` was recovered only loosely, with a median
#' relative error of 0.085 (0.118 on the log scale with a wide prior). The
#' five rates were recovered with median errors between 0.025 and 0.061.
#' Fix `l0` and `w0` at measured values where they are known, or give them
#' an informative prior.
#'
#' A realisation whose integration fails, or that lies outside the domain,
#' stops the evaluation by default (`on_failure = "stop"`), with an error
#' that names the parameter vector. In a calibration this means that one
#' failing member ends the whole run. Set `on_failure = "na"` to record
#' such a realisation as an `NA` row instead, which the calibration drops
#' from the update and counts in `n_failures`.
#'
#' @param times Numeric vector of strictly increasing observation times in
#'   days, length at least two. The first entry is the initial time.
#' @param drivers A data frame with a numeric `time` column (days) and the
#'   driver columns `temp` (mean air temperature, degrees C), `radn`
#'   (incident radiation, non-negative) and `moisture` (soil-moisture
#'   index between 0 and 1). The `time` column must cover `times`. Other
#'   columns, of any type (a date, a site name), are ignored.
#' @param f_temp,s_switch,q_resp,g_rate Functions of one number, or `NULL`
#'   (default) for the default forms given in Details: the temperature
#'   response of leaf expansion, the senescence switch on the temperature
#'   sum, the temperature response of respiration and the thermal-time
#'   rate.
#' @param solver Character. `"rk4"` (default) or `"desolve"`, as in
#'   [ode_forward_model()].
#' @param n_steps Integer. Fixed RK4 sub-steps between observation times
#'   (default `10L`).
#' @param scale Character. `"natural"` (the default) calibrates the
#'   parameters as they are, under the names `c1` to `w0`; `"log"`
#'   calibrates their logarithms, under the names `log_c1` to `log_w0`.
#'   See Details.
#' @param on_failure Character. `"stop"` (default) stops on the first
#'   realisation whose integration fails or that lies outside the domain;
#'   `"na"` records it as an `NA` row.
#' @param ... Further policy arguments forwarded to
#'   [pesto_forward_model()] via [ode_forward_model()] (for example
#'   `parallel`, `fidelity`, `label`).
#'
#' @return A [pesto_forward_model()] S7 object with `param_names`
#'   `c("c1", "c2", "c3", "d1", "d2", "l0", "w0")` on the natural scale
#'   and the same names with the prefix `log_` on the log scale, and
#'   `n_obs = 2 * (length(times) - 1)`.
#' @references
#' Yan, W. & Hunt, L. A. (1999). An equation for modelling the
#' temperature response of plants using only the cardinal temperatures.
#' *Annals of Botany*, 84(5), 607--614. \doi{10.1006/anbo.1999.0955}
#' @seealso [crop_growth_forward_model()] for the single-state logistic
#'   template; [ode_forward_model()] for the generic builder and its
#'   `drivers`; [pesto_ies_callback()] for calibration.
#' @examples
#' # A synthetic 150-day season: warming, brightening, moisture falling.
#' day <- 0:150
#' weather <- data.frame(
#'   time     = day,
#'   temp     = 10 + 10 * day / 150,
#'   radn     = 10 + 8 * day / 150,
#'   moisture = 0.9 - 0.4 * day / 150
#' )
#' fm <- crop_lai_biomass_forward_model(times = seq(0, 150, by = 15),
#'                                      drivers = weather)
#' truth <- matrix(c(0.25, 0.05, 0.08, 1.5, 0.01, 0.05, 5), nrow = 1L,
#'                 dimnames = list(NULL, fm@param_names))
#' out <- pesto_evaluate(fm, truth)
#' round(matrix(out, ncol = 2L, dimnames = list(NULL, c("L", "W"))), 2)
#'
#' # On the log scale the same trajectory comes from log(truth), under the
#' # names log_c1 to log_w0.
#' fm_log <- crop_lai_biomass_forward_model(times = seq(0, 150, by = 15),
#'                                          drivers = weather, scale = "log")
#' fm_log@param_names
#' log_truth <- log(truth)
#' colnames(log_truth) <- fm_log@param_names
#' all.equal(pesto_evaluate(fm_log, log_truth)[], out[])
#' @export
crop_lai_biomass_forward_model <- function(times,
                                           drivers,
                                           f_temp = NULL,
                                           s_switch = NULL,
                                           q_resp = NULL,
                                           g_rate = NULL,
                                           solver = c("rk4", "desolve"),
                                           n_steps = 10L,
                                           scale = c("natural", "log"),
                                           on_failure = c("stop", "na"),
                                           ...) {
  solver     <- match.arg(solver)
  scale      <- match.arg(scale)
  on_failure <- match.arg(on_failure)
  times      <- as.numeric(times)
  drivers    <- .check_crop_drivers(drivers)
  f_temp   <- .crop_response(f_temp, .crop_f_temp, "f_temp")
  s_switch <- .crop_response(s_switch, .crop_s_switch, "s_switch")
  q_resp   <- .crop_response(q_resp, .crop_q_resp, "q_resp")
  g_rate   <- .crop_response(g_rate, .crop_g_rate, "g_rate")

  # State order is (L, W, I); I is the temperature sum, integrated with
  # the crop states and not observed.
  derivs <- function(t, y, theta, u) {
    lai  <- y[[1L]]
    w    <- y[[2L]]
    tsum <- y[[3L]]
    temp <- u[["temp"]]
    m    <- u[["moisture"]]
    ft   <- f_temp(temp)
    c(
      theta[["c1"]] * ft * lai * m - theta[["c2"]] * ft * lai^2 -
        theta[["c3"]] * s_switch(tsum) * lai,
      theta[["d1"]] * u[["radn"]] * (1 - exp(-0.5 * lai)) * m -
        theta[["d2"]] * q_resp(temp) * w,
      g_rate(temp)
    )
  }

  observe_lai_biomass <- function(traj, theta) {
    c(traj[-1L, 1L], traj[-1L, 2L])
  }

  # On the log scale the calibrated vector holds logarithms under log_
  # names; the map returns the natural values under the names the
  # equations use.
  natural_names <- c("c1", "c2", "c3", "d1", "d2", "l0", "w0")
  param_names <- natural_names
  if (scale == "log") param_names <- paste0("log_", natural_names)
  from_log <- function(theta) {
    stats::setNames(exp(as.numeric(theta)), natural_names)
  }

  .ode_build(
    derivs          = derivs,
    y0              = function(theta) {
      c(L = theta[["l0"]], W = theta[["w0"]], I = 0)
    },
    times           = times,
    param_names     = param_names,
    observe         = observe_lai_biomass,
    solver          = solver,
    n_steps         = n_steps,
    desolve_method  = "lsoda",
    n_obs           = 2L * (length(times) - 1L),
    drivers         = drivers,
    on_failure      = on_failure,
    warn_on_failure = FALSE,
    theta_check     = if (scale == "natural") .crop_check_domain,
    theta_map       = if (scale == "log") from_log,
    ...
  )
}


#' SEIR Compartmental Forward Model
#'
#' A ready-to-use [ode_forward_model()] specialisation for the classic
#' Susceptible-Exposed-Infectious-Recovered epidemic model on a closed
#' population (Anderson & May 1991). The four states evolve as
#' \deqn{\dot S = -\beta S I / N,\quad
#'       \dot E = \beta S I / N - \sigma E,}
#' \deqn{\dot I = \sigma E - \gamma I,\quad \dot R = \gamma I,}
#' with transmission rate \eqn{\beta}, latency rate \eqn{\sigma} (mean
#' incubation \eqn{1/\sigma}), and recovery rate \eqn{\gamma} (mean
#' infectious period \eqn{1/\gamma}). The basic reproduction number is
#' \eqn{R_0 = \beta / \gamma}.
#'
#' @details
#' The calibration parameters are `beta`, `sigma`, and `gamma`. The
#' population size `n_pop` and the initial infectious count `i0` are
#' fixed structural constants of the template (an outbreak seeded with
#' `i0` infectious individuals, `n_pop - i0` susceptible, and nobody
#' exposed or recovered). By default the forward map returns the
#' **infectious prevalence** \eqn{I(t)} at every time after the first --
#' the compartment a case-count series tracks -- so the object calibrates
#' directly against an observed epidemic curve through
#' [pesto_ies_callback()]. Supply a custom `observe` through
#' [ode_forward_model()] to read a different compartment (for example the
#' incidence \eqn{\sigma E}).
#'
#' @param times Numeric vector of strictly increasing observation times
#'   (days), length at least two. The first entry is the outbreak start.
#' @param n_pop Numeric. Total (closed) population size. Default `1000`.
#' @param i0 Numeric. Initial infectious count at `times[1]`. Default
#'   `1`. Must be positive and below `n_pop`.
#' @param solver Character. `"rk4"` (default) or `"desolve"`, as in
#'   [ode_forward_model()].
#' @param n_steps Integer. Fixed RK4 sub-steps between observation times
#'   (default `10L`).
#' @param on_failure Character. `"na"` (default) or `"stop"`, as in
#'   [ode_forward_model()]: left at its default, a failed realisation
#'   becomes an `NA` row and the evaluation warns once.
#' @param ... Further policy arguments forwarded to
#'   [pesto_forward_model()] via [ode_forward_model()].
#'
#' @return A [pesto_forward_model()] S7 object with `param_names`
#'   `c("beta", "sigma", "gamma")` and `n_obs = length(times) - 1L`,
#'   emitting the infectious prevalence trajectory.
#' @references
#' Anderson, R. M. & May, R. M. (1991). *Infectious Diseases of Humans:
#' Dynamics and Control*. Oxford University Press.
#' @seealso [ode_forward_model()] for the generic builder;
#'   [crop_growth_forward_model()] for the crop template;
#'   [pesto_ies_callback()] for calibration.
#' @examples
#' # Simulate an outbreak curve at a known (beta, sigma, gamma).
#' times <- seq(0, 60, by = 5)
#' fm <- seir_forward_model(times = times, n_pop = 1000, i0 = 1)
#' truth <- matrix(c(0.6, 0.2, 0.1), nrow = 1L,
#'                 dimnames = list(NULL, c("beta", "sigma", "gamma")))
#' round(as.numeric(pesto_evaluate(fm, truth)), 1)
#' @export
seir_forward_model <- function(times,
                               n_pop = 1000,
                               i0 = 1,
                               solver = c("rk4", "desolve"),
                               n_steps = 10L,
                               on_failure = c("na", "stop"),
                               ...) {
  warn_on_failure <- missing(on_failure)
  solver     <- match.arg(solver)
  on_failure <- match.arg(on_failure)
  times      <- as.numeric(times)
  .assert_positive_scalar(n_pop, "n_pop")
  .assert_positive_scalar(i0, "i0")
  if (i0 >= n_pop) {
    stop("`i0` must be smaller than `n_pop`.", call. = FALSE)
  }

  # State order is (S, E, I, R); the closed-population SEIR right-hand
  # side. Compartment four (R) closes the conservation law S+E+I+R = N.
  derivs <- function(t, y, theta) {
    s <- y[[1L]]; e <- y[[2L]]; i <- y[[3L]]
    beta  <- theta[["beta"]]
    sigma <- theta[["sigma"]]
    gamma <- theta[["gamma"]]
    new_inf <- beta * s * i / n_pop
    c(
      -new_inf,
      new_inf - sigma * e,
      sigma * e - gamma * i,
      gamma * i
    )
  }

  # Read the infectious compartment (state 3) at every time after t0.
  observe_infectious <- function(traj, theta) {
    traj[-1L, 3L]
  }

  # on_failure is passed on only when it was set, so that the builder
  # still sees its default and warns.
  args <- list(
    derivs      = derivs,
    y0          = c(S = n_pop - i0, E = 0, I = i0, R = 0),
    times       = times,
    param_names = c("beta", "sigma", "gamma"),
    observe     = observe_infectious,
    solver      = solver,
    n_steps     = as.integer(n_steps),
    n_obs       = length(times) - 1L
  )
  if (!warn_on_failure) args$on_failure <- on_failure
  do.call(ode_forward_model, c(args, list(...)))
}


# Internal: validate the shared ODE-template inputs ---------------------

#' Validate inputs common to the ODE forward-model templates
#'
#' Checks the derivative callable, the initial state (vector or
#' `function(theta)`), the time grid (numeric, strictly increasing,
#' length >= 2), the optional observation map, the sub-step count, and --
#' for `solver = "desolve"` -- the optional `deSolve` Suggests dependency.
#'
#' @noRd
#' @keywords internal
.check_ode_inputs <- function(derivs, y0, times, observe, n_steps, solver) {
  .assert_function(derivs, "derivs")
  if (!is.function(y0) && !is.numeric(y0)) {
    stop("`y0` must be a numeric vector or a function(theta).",
         call. = FALSE)
  }
  .assert_numeric_vector(times, "times")
  if (length(times) < 2L || any(!is.finite(times)) ||
      any(diff(times) <= 0)) {
    stop("`times` must be a strictly increasing numeric vector of length >= 2.",
         call. = FALSE)
  }
  if (!is.null(observe) && !is.function(observe)) {
    stop("`observe` must be a function(traj, theta) or NULL.",
         call. = FALSE)
  }
  if (length(n_steps) != 1L || !is.finite(n_steps) ||
      as.integer(n_steps) < 1L) {
    stop("`n_steps` must be a single positive integer.", call. = FALSE)
  }
  if (solver == "desolve" && !requireNamespace("deSolve", quietly = TRUE)) {
    stop(
      paste0(
        "`solver = \"desolve\"` requires the 'deSolve' package. ",
        "Install it, or use the default solver = \"rk4\"."
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}


# Internal: driver series -----------------------------------------------

#' Validate a driver table and return its grid and value matrix
#'
#' Returns `list(time, values)`: the numeric time grid and a numeric
#' matrix with one named column per driver.
#'
#' @noRd
#' @keywords internal
.check_ode_drivers <- function(drivers, times) {
  if (!is.data.frame(drivers) && !is.matrix(drivers)) {
    stop("`drivers` must be a data frame or a matrix, or NULL.",
         call. = FALSE)
  }
  drivers <- as.data.frame(drivers)
  if (!"time" %in% names(drivers)) {
    stop("`drivers` must have a numeric `time` column.", call. = FALSE)
  }
  driver_names <- setdiff(names(drivers), "time")
  if (length(driver_names) == 0L || any(!nzchar(driver_names))) {
    stop("`drivers` must have at least one named driver column besides `time`.",
         call. = FALSE)
  }
  numeric_cols <- vapply(drivers, is.numeric, logical(1L))
  if (!all(numeric_cols)) {
    stop(
      sprintf("`drivers` columns must be numeric; not numeric: %s.",
              paste(names(drivers)[!numeric_cols], collapse = ", ")),
      call. = FALSE
    )
  }

  grid <- as.numeric(drivers[["time"]])
  values <- as.matrix(drivers[, driver_names, drop = FALSE])
  storage.mode(values) <- "double"
  if (length(grid) < 2L || any(!is.finite(grid)) || any(diff(grid) <= 0)) {
    stop("`drivers$time` must be strictly increasing, finite, length >= 2.",
         call. = FALSE)
  }
  if (any(!is.finite(values))) {
    stop("`drivers` holds a missing or non-finite value.", call. = FALSE)
  }
  if (grid[1L] > times[1L] || grid[length(grid)] < times[length(times)]) {
    stop(
      sprintf(
        paste0("`drivers$time` spans [%g, %g] but `times` spans [%g, %g]; ",
               "the driver grid must cover every integration time."),
        grid[1L], grid[length(grid)], times[1L], times[length(times)]
      ),
      call. = FALSE
    )
  }
  list(time = grid, values = values)
}


#' Build the linear interpolant of a validated driver table
#'
#' Returns `function(t) -> named numeric`, the driver values at `t`.
#' Outside the grid the end values are held: the time is clamped to the
#' grid, so no value the series does not hold is returned.
#'
#' @noRd
#' @keywords internal
.ode_driver_interpolator <- function(drv) {
  grid   <- drv$time
  values <- drv$values
  slopes <- diff(values) / diff(grid)
  driver_names <- colnames(values)
  t_first <- grid[1L]
  t_last  <- grid[length(grid)]
  function(t) {
    t <- min(max(t, t_first), t_last)
    i <- findInterval(t, grid, rightmost.closed = TRUE, all.inside = TRUE)
    u <- values[i, , drop = TRUE] + (t - grid[i]) * slopes[i, , drop = TRUE]
    names(u) <- driver_names
    u
  }
}


#' Check that a driven right-hand side accepts the driver argument
#'
#' @noRd
#' @keywords internal
.check_driven_derivs <- function(derivs) {
  args <- names(formals(derivs))
  if (length(args) < 4L && !"..." %in% args) {
    stop(
      paste0("With `drivers`, `derivs` must have the signature ",
             "function(t, y, theta, u)."),
      call. = FALSE
    )
  }
  invisible(TRUE)
}


# Internal: the weather-driven crop template ----------------------------

#' Check the driver columns the leaf-area and biomass template needs
#'
#' Returns a data frame of the four columns the template uses; any other
#' column is dropped here, whatever its type.
#'
#' @noRd
#' @keywords internal
.check_crop_drivers <- function(drivers) {
  if (!is.data.frame(drivers) && !is.matrix(drivers)) {
    stop("`drivers` must be a data frame or a matrix.", call. = FALSE)
  }
  drivers <- as.data.frame(drivers)
  needed  <- c("time", "temp", "radn", "moisture")
  absent  <- setdiff(needed, names(drivers))
  if (length(absent) > 0L) {
    stop(
      sprintf("`drivers` lacks these columns: %s.",
              paste(absent, collapse = ", ")),
      call. = FALSE
    )
  }
  moisture <- drivers[["moisture"]]
  if (is.numeric(moisture) && any(moisture < 0 | moisture > 1, na.rm = TRUE)) {
    stop("`drivers$moisture` must lie between 0 and 1.", call. = FALSE)
  }
  radn <- drivers[["radn"]]
  if (is.numeric(radn) && any(radn < 0, na.rm = TRUE)) {
    stop("`drivers$radn` must be non-negative.", call. = FALSE)
  }
  drivers[, needed, drop = FALSE]
}


#' Domain of the leaf-area and biomass template: all parameters >= 0
#'
#' Returns `NULL` inside the domain, otherwise the sentence the domain
#' error carries.
#'
#' @noRd
#' @keywords internal
.crop_check_domain <- function(theta) {
  outside <- !(theta >= 0)
  if (!any(outside)) return(NULL)
  sprintf(
    paste0("%s, but the seven parameters of ",
           "crop_lai_biomass_forward_model() must be non-negative. ",
           "Calibrate with scale = \"log\", on which every member is valid."),
    .fm_theta_text(theta[outside])
  )
}


#' Resolve a user response function, or fall back to the default form
#'
#' @noRd
#' @keywords internal
.crop_response <- function(fn, default, name) {
  if (is.null(fn)) return(default)
  if (!is.function(fn)) {
    stop(sprintf("`%s` must be a function of one number, or NULL.", name),
         call. = FALSE)
  }
  fn
}


#' Default temperature response: cardinal beta function (0, 25, 35 C)
#'
#' @noRd
#' @keywords internal
.crop_f_temp <- function(temp) {
  if (temp <= 0 || temp >= 35) return(0)
  (35 - temp) / 10 * (temp / 25)^2.5
}


#' Default senescence switch: logistic on the temperature sum
#'
#' @noRd
#' @keywords internal
.crop_s_switch <- function(tsum) {
  1 / (1 + exp(-(tsum - 1100) / 80))
}


#' Default respiration response: Q10 of 2 about 20 C
#'
#' @noRd
#' @keywords internal
.crop_q_resp <- function(temp) {
  2^((temp - 20) / 10)
}


#' Default thermal-time rate: degrees above a base of 0 C
#'
#' @noRd
#' @keywords internal
.crop_g_rate <- function(temp) {
  max(temp, 0)
}


# Internal: attach parameter names to a single theta row ----------------

#' Coerce one `theta` row to a named numeric vector for `derivs`
#'
#' @noRd
#' @keywords internal
.ode_named_theta <- function(theta_row, param_names) {
  v <- as.numeric(theta_row)
  nm <- colnames(theta_row)
  if (length(param_names) > 0L) {
    nm <- param_names
  } else if (is.null(nm)) {
    nm <- paste0("par", seq_along(v))
  }
  names(v) <- nm
  v
}


# Internal: integrate one realisation over the time grid ----------------

#' Integrate one ODE realisation, dispatching on the chosen solver
#'
#' Returns a `length(times) x n_state` trajectory matrix (states at each
#' observation time, including the initial time as row one).
#'
#' @noRd
#' @keywords internal
.ode_integrate <- function(derivs, y0, times, theta, solver, n_steps,
                           desolve_method) {
  if (solver == "desolve") {
    return(.ode_integrate_desolve(derivs, y0, times, theta, desolve_method))
  }
  .ode_integrate_rk4(derivs, y0, times, theta, n_steps)
}


#' Self-contained fixed-step classical RK4 integrator
#'
#' Advances the state from each observation time to the next in
#' `n_steps` equal RK4 sub-steps, recording the state at every
#' observation time. No external dependency.
#'
#' @noRd
#' @keywords internal
.ode_integrate_rk4 <- function(derivs, y0, times, theta, n_steps) {
  n_state <- length(y0)
  n_time  <- length(times)
  traj    <- matrix(NA_real_, nrow = n_time, ncol = n_state)
  traj[1L, ] <- y0
  y <- y0

  for (k in seq_len(n_time - 1L)) {
    h <- (times[k + 1L] - times[k]) / n_steps
    t <- times[k]
    for (s in seq_len(n_steps)) {
      k1 <- as.numeric(derivs(t, y, theta))
      k2 <- as.numeric(derivs(t + h / 2, y + h / 2 * k1, theta))
      k3 <- as.numeric(derivs(t + h / 2, y + h / 2 * k2, theta))
      k4 <- as.numeric(derivs(t + h, y + h * k3, theta))
      y <- y + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
      t <- t + h
      if (!all(is.finite(y))) {
        stop(sprintf(
          "the RK4 integration reached a non-finite state at t = %g.", t
        ), call. = FALSE)
      }
    }
    traj[k + 1L, ] <- y
  }
  traj
}


#' Integrate via `deSolve::ode()` (optional Suggests path)
#'
#' Delegates to `deSolve::ode()` with the requested method and returns
#' the state columns aligned to the template's trajectory convention
#' (rows = observation times, columns = states, no time column).
#'
#' @noRd
#' @keywords internal
.ode_integrate_desolve <- function(derivs, y0, times, theta, desolve_method) {
  rhs <- function(t, state, parms) {
    list(as.numeric(derivs(t, state, parms)))
  }
  # deSolve reports trouble as warnings and returns the rows it reached;
  # both are collected so a short run is a failure with the solver's words.
  # After a successful run the collected warnings are raised again.
  solver_warnings <- list()
  out <- withCallingHandlers(
    deSolve::ode(
      y      = y0,
      times  = times,
      func   = rhs,
      parms  = theta,
      method = desolve_method
    ),
    warning = function(w) {
      solver_warnings[[length(solver_warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  warning_text <- vapply(solver_warnings, conditionMessage, character(1L))
  istate <- attr(out, "istate")
  short_run <- nrow(out) != length(times)
  row_bad <- which(!is.finite(rowSums(out)))
  not_finite <- length(row_bad) > 0L
  if (short_run || not_finite || (!is.null(istate) && istate[1L] < 0L)) {
    stop(
      sprintf(
        "deSolve (%s) %s at t = %g of %g: %s",
        desolve_method,
        if (not_finite) "reached a non-finite state" else "stopped",
        if (not_finite) out[row_bad[1L], 1L] else out[nrow(out), 1L],
        times[length(times)],
        if (length(warning_text) > 0L) {
          paste(unique(warning_text), collapse = " ")
        } else {
          "no message."
        }
      ),
      call. = FALSE
    )
  }
  for (w in solver_warnings[!duplicated(warning_text)]) warning(w)
  # deSolve returns a matrix whose first column is time; drop it to match
  # the RK4 path's (n_time x n_state) state-only trajectory.
  state <- out[, -1L, drop = FALSE]
  matrix(as.numeric(state), nrow = length(times))
}


# Internal: describe one failed realisation -----------------------------

#' Record a failed realisation with its parameter vector and the cause
#'
#' Returns a `pesto_ode_failure` list: `reason`, the condition's message,
#' and `condition`, an error of class `pesto_integration_error` whose
#' message names the realisation, its parameter vector and the reason. The
#' condition also carries `reason`, so a per-row evaluation can report the
#' cause without repeating the parameter vector.
#'
#' @noRd
#' @keywords internal
.ode_failure <- function(i, nreal, theta_i, condition) {
  reason <- conditionMessage(condition)
  msg <- sprintf(
    "ODE integration failed for realisation %d of %d at theta = (%s): %s",
    i, nreal, .fm_theta_text(theta_i), reason
  )
  structure(
    list(
      reason    = reason,
      condition = structure(
        class = c("pesto_integration_error", "error", "condition"),
        list(message = msg, call = NULL, reason = reason)
      )
    ),
    class = "pesto_ode_failure"
  )
}


#' Stop on a realisation outside the template's parameter domain
#'
#' Raises an error of class `pesto_domain_error`, distinct from an
#' integration failure; `outside` is the template's sentence naming the
#' offending parameters.
#'
#' @noRd
#' @keywords internal
.ode_stop_domain <- function(i, nreal, theta_i, outside) {
  msg <- sprintf(
    "parameter outside the domain for realisation %d of %d at theta = (%s): %s",
    i, nreal, .fm_theta_text(theta_i), outside
  )
  stop(structure(
    class = c("pesto_domain_error", "error", "condition"),
    list(message = msg, call = NULL, reason = outside)
  ))
}


# Internal: default observation map -- state one after the initial time -

#' Default ODE observation map: state variable one at every later time
#'
#' @noRd
#' @keywords internal
.ode_default_observe <- function(traj, theta) {
  traj[-1L, 1L]
}


# Internal: assemble per-realisation outputs into an nreal x nobs matrix -

#' Bind ODE per-realisation observation vectors into a result matrix
#'
#' Mirrors the apsimx adapter's assembler: the observation width is the
#' longest successful realisation, or the declared `n_obs` when none
#' succeeded; a realisation that failed (`NULL`) or returned the wrong
#' width becomes an `NA` row.
#'
#' @noRd
#' @keywords internal
.ode_bind_rows <- function(rows, nreal, n_obs, reasons) {
  widths <- vapply(rows,
                   function(v) if (is.null(v)) 0L else length(v),
                   integer(1L))
  nobs <- max(c(0L, widths))
  if (nobs == 0L && !is.na(n_obs)) nobs <- as.integer(n_obs)
  if (nobs == 0L) {
    first <- reasons[!is.na(reasons)][1L]
    stop(structure(
      class = c("pesto_integration_error", "error", "condition"),
      list(
        message = paste(
          "ode_forward_model: no realisation produced a usable output",
          "vector. First failure:", first
        ),
        call = NULL, reason = first
      )
    ))
  }
  out <- matrix(NA_real_, nrow = nreal, ncol = nobs)
  for (i in seq_len(nreal)) {
    v <- rows[[i]]
    if (!is.null(v) && length(v) == nobs && all(is.finite(v))) {
      out[i, ] <- as.numeric(v)
    }
  }
  out
}
