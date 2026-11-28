# Tests for the ODE / compartmental forward-model templates: the generic
# ode_forward_model() builder, the crop-growth and SEIR specialisations,
# the RK4 / deSolve solver agreement, input validation, the NA-failure
# contract, and -- the headline -- forward-simulate-then-invert recovery
# of known parameters through pesto_ies_callback().

# Generic builder -------------------------------------------------------

test_that("ode_forward_model integrates a scalar linear ODE accurately", {
  # dy/dt = -k y has the closed form y(t) = y0 exp(-k t).
  fm <- ode_forward_model(
    derivs      = function(t, y, theta) -theta[["k"]] * y,
    y0          = c(y = 1),
    times       = seq(0, 4, by = 1),
    param_names = "k"
  )
  expect_true(S7::S7_inherits(fm, pesto_forward_model))
  theta <- matrix(0.5, nrow = 1L, dimnames = list(NULL, "k"))
  out <- as.numeric(pesto_evaluate(fm, theta))
  expect_equal(out, exp(-0.5 * (1:4)), tolerance = 1e-4)
})

test_that("a theta-dependent initial state is honoured", {
  # y0 itself is a calibrated parameter; observe the state at t = 1.
  fm <- ode_forward_model(
    derivs      = function(t, y, theta) -0.3 * y,
    y0          = function(theta) c(y = theta[["y0"]]),
    times       = c(0, 1),
    param_names = "y0"
  )
  out <- as.numeric(pesto_evaluate(fm, matrix(c(2, 5), ncol = 1L,
                                             dimnames = list(NULL, "y0"))))
  expect_equal(out, c(2, 5) * exp(-0.3), tolerance = 1e-4)
})

test_that("the rk4 and desolve solvers agree on a smooth system", {
  skip_if_not_installed("deSolve")
  times <- seq(0, 120, by = 15)
  truth <- matrix(c(0.06, 1400, 20), nrow = 1L,
                  dimnames = list(NULL, c("r", "b_max", "b0")))
  rk4 <- crop_growth_forward_model(times = times, solver = "rk4")
  ds  <- crop_growth_forward_model(times = times, solver = "desolve")
  expect_equal(as.numeric(pesto_evaluate(rk4, truth)),
               as.numeric(pesto_evaluate(ds, truth)),
               tolerance = 1e-2)
})

# Driver series ---------------------------------------------------------

# A piecewise-linear driver on an irregular grid. For dy/dt = -k u(t) y the
# exact solution of the interpolated problem is y0 exp(-k U(t)), where U is
# the integral of the interpolant: the cumulative trapezoid of the knots,
# evaluated between knots by integrating the linear segment.
driver_grid <- c(0, 1.5, 2, 4, 5.5, 7, 8)
driver_vals <- c(1.0, 2.2, 0.4, 1.8, 3.0, 0.9, 1.5)
driver_integral <- function(t) {
  vapply(t, function(s) {
    i  <- findInterval(s, driver_grid, rightmost.closed = TRUE,
                       all.inside = TRUE)
    knots_area <- c(0, cumsum(diff(driver_grid) *
                                (head(driver_vals, -1L) + driver_vals[-1L]) / 2))
    slope <- (driver_vals[i + 1L] - driver_vals[i]) /
      (driver_grid[i + 1L] - driver_grid[i])
    dt <- s - driver_grid[i]
    knots_area[i] + driver_vals[i] * dt + slope * dt^2 / 2
  }, numeric(1L))
}
driven_decay <- function(times, solver, n_steps = 10L) {
  ode_forward_model(
    derivs      = function(t, y, theta, u) -theta[["k"]] * u[["u"]] * y,
    y0          = c(y = 2),
    times       = times,
    param_names = "k",
    solver      = solver,
    n_steps     = n_steps,
    drivers     = data.frame(time = driver_grid, u = driver_vals),
    on_failure  = "stop"
  )
}

test_that("a driven ODE matches its closed form with the RK4 solver", {
  # With every sub-step on a straight segment of the driver, the only error
  # left is RK4 truncation: it falls by 2^4 when the step halves, and is
  # below 1e-6 at 64 sub-steps per observation interval.
  times <- c(0, 2, 4, 7, 8)
  theta <- matrix(0.3, nrow = 1L, dimnames = list(NULL, "k"))
  exact <- 2 * exp(-0.3 * driver_integral(times[-1L]))
  rel_err <- function(n_steps) {
    out <- as.numeric(pesto_evaluate(driven_decay(times, "rk4", n_steps),
                                     theta))
    max(abs(out - exact) / exact)
  }
  expect_lt(rel_err(64L), 1e-6)
  order_ratio <- rel_err(8L) / rel_err(16L)
  expect_gt(order_ratio, 12)
  expect_lt(order_ratio, 20)
})

test_that("a driven ODE matches its closed form with deSolve", {
  skip_if_not_installed("deSolve")
  times <- c(0, 2, 4, 7, 8)
  fm    <- driven_decay(times, "desolve")
  theta <- matrix(0.3, nrow = 1L, dimnames = list(NULL, "k"))
  out   <- as.numeric(pesto_evaluate(fm, theta))
  exact <- 2 * exp(-0.3 * driver_integral(times[-1L]))
  expect_lt(max(abs(out - exact) / exact), 1e-4)

  rk4 <- as.numeric(pesto_evaluate(driven_decay(times, "rk4", 64L), theta))
  expect_lt(max(abs(out - rk4) / rk4), 1e-4)
})

test_that("RK4 sub-steps off the driver grid stay close to the closed form", {
  # Steps of 0.7 days straddle the knots; accuracy drops but stays small.
  times <- seq(0, 7, by = 3.5)
  fm    <- driven_decay(times, "rk4", n_steps = 5L)
  theta <- matrix(0.3, nrow = 1L, dimnames = list(NULL, "k"))
  out   <- as.numeric(pesto_evaluate(fm, theta))
  exact <- 2 * exp(-0.3 * driver_integral(times[-1L]))
  expect_lt(max(abs(out - exact) / exact), 1e-2)
})

test_that("a linear driver reproduces the quadratic closed form", {
  # dy/dt = u(t) with u(t) = t: the interpolant is exact, y = y0 + t^2 / 2.
  fm <- ode_forward_model(
    derivs  = function(t, y, theta, u) u[["u"]],
    y0      = c(y = 1),
    times   = c(0, 1, 3, 6),
    drivers = data.frame(time = c(0, 6), u = c(0, 6))
  )
  out <- as.numeric(pesto_evaluate(fm, matrix(0, nrow = 1L)))
  expect_equal(out, 1 + c(1, 3, 6)^2 / 2, tolerance = 1e-10)
})

test_that("drivers reach derivs by name at the current time", {
  seen <- new.env()
  fm <- ode_forward_model(
    derivs = function(t, y, theta, u) {
      seen$names <- names(u)
      seen$ok <- c(seen$ok, isTRUE(all.equal(u[["b"]], 10 * t)))
      0 * y
    },
    y0      = c(y = 0),
    times   = c(0, 1, 2),
    n_steps = 3L,
    drivers = cbind(time = c(0, 2), a = c(1, 1), b = c(0, 20))
  )
  pesto_evaluate(fm, matrix(0, nrow = 1L))
  expect_identical(seen$names, c("a", "b"))
  expect_true(all(seen$ok))
})

test_that("ode_forward_model rejects malformed drivers", {
  d4 <- function(t, y, theta, u) -y
  expect_error(
    ode_forward_model(d4, c(y = 1), c(0, 1), drivers = list(time = 0:1)),
    "data frame"
  )
  expect_error(
    ode_forward_model(d4, c(y = 1), c(0, 1),
                      drivers = data.frame(t = 0:1, u = 1)),
    "`time` column"
  )
  expect_error(
    ode_forward_model(d4, c(y = 1), c(0, 1),
                      drivers = data.frame(time = 0:1)),
    "driver column"
  )
  expect_error(
    ode_forward_model(d4, c(y = 1), c(0, 1),
                      drivers = data.frame(time = c(0, 0, 1), u = 1)),
    "strictly increasing"
  )
  expect_error(
    ode_forward_model(d4, c(y = 1), c(0, 2),
                      drivers = data.frame(time = 0:1, u = 1)),
    "cover"
  )
  expect_error(
    ode_forward_model(d4, c(y = 1), c(0, 1),
                      drivers = data.frame(time = 0:1, u = c(1, NA))),
    "non-finite"
  )
  expect_error(
    ode_forward_model(d4, c(y = 1), c(0, 1),
                      drivers = data.frame(time = 0:1, u = c("a", "b"))),
    "numeric"
  )
  expect_error(
    ode_forward_model(function(t, y, theta) -y, c(y = 1), c(0, 1),
                      drivers = data.frame(time = 0:1, u = 1)),
    "function\\(t, y, theta, u\\)"
  )
})

# Validation ------------------------------------------------------------

test_that("ode_forward_model rejects malformed inputs", {
  ok_derivs <- function(t, y, theta) -y
  expect_error(ode_forward_model(ok_derivs, c(y = 1), times = 0),
               "strictly increasing")
  expect_error(ode_forward_model(ok_derivs, c(y = 1), times = c(0, 0, 1)),
               "strictly increasing")
  expect_error(ode_forward_model("not a function", c(y = 1), times = c(0, 1)),
               "derivs")
  expect_error(ode_forward_model(ok_derivs, "bad", times = c(0, 1)),
               "y0")
  expect_error(
    ode_forward_model(ok_derivs, c(y = 1), times = c(0, 1), n_steps = 0L),
    "n_steps"
  )
})

test_that("a failing realisation becomes an NA row, not an error", {
  # derivs errors only for the second realisation (k < 0 sentinel).
  fm <- ode_forward_model(
    derivs = function(t, y, theta) {
      if (theta[["k"]] < 0) stop("bad parameter")
      -theta[["k"]] * y
    },
    y0          = c(y = 1),
    times       = c(0, 1, 2),
    param_names = "k",
    on_failure  = "na"
  )
  theta <- matrix(c(0.5, -1), ncol = 1L, dimnames = list(NULL, "k"))
  out <- pesto_evaluate(fm, theta)
  expect_equal(dim(out), c(2L, 2L))
  expect_identical(attr(out, "n_failures"), 1L)
  expect_true(all(is.na(out[2L, ])))
  expect_true(all(is.finite(out[1L, ])))
})

# Crop-growth template --------------------------------------------------

test_that("crop_growth_forward_model produces a sigmoid that recovers", {
  set.seed(101L)
  times <- seq(0, 120, by = 15)
  fm    <- crop_growth_forward_model(times = times)
  expect_identical(fm@n_obs, length(times) - 1L)

  truth_v <- c(r = 0.06, b_max = 1400, b0 = 20)
  truth   <- matrix(truth_v, nrow = 1L, dimnames = list(NULL, names(truth_v)))
  biomass <- as.numeric(pesto_evaluate(fm, truth))
  # A logistic curve: monotone increasing, approaching but below b_max.
  expect_true(all(diff(biomass) > 0))
  expect_true(max(biomass) < truth_v[["b_max"]])

  # Forward-simulate-then-invert: the posterior mean is far closer to the
  # truth than the prior mean (relative parameter error contracts).
  nreal <- 120L
  obs        <- biomass + stats::rnorm(length(biomass), sd = 20)
  names(obs) <- paste0("t", seq_along(obs))
  prior <- cbind(
    r     = stats::runif(nreal, 0.02, 0.12),
    b_max = stats::runif(nreal, 900, 2000),
    b0    = stats::runif(nreal, 5, 60)
  )
  fit  <- pesto_ies_callback(fm, prior, obs, obs_sd = 20, noptmax = 8L,
                             verbose = FALSE)
  post <- colMeans(as.matrix(fit$par_ensemble[, -1L]))[names(truth_v)]

  rel <- function(p) sqrt(mean(((p - truth_v) / truth_v)^2))
  expect_lt(rel(post), 0.10)
  expect_lt(rel(post), rel(colMeans(prior)))
})

# SEIR template ---------------------------------------------------------

test_that("seir_forward_model produces an epidemic curve that recovers", {
  set.seed(202L)
  times <- seq(0, 60, by = 5)
  fm    <- seir_forward_model(times = times, n_pop = 1000, i0 = 1)
  expect_identical(fm@n_obs, length(times) - 1L)

  truth_v <- c(beta = 0.6, sigma = 0.2, gamma = 0.1)
  truth   <- matrix(truth_v, nrow = 1L, dimnames = list(NULL, names(truth_v)))
  prev    <- as.numeric(pesto_evaluate(fm, truth))
  # An epidemic curve: rises to a single peak then declines.
  expect_gt(which.max(prev), 1L)
  expect_lt(which.max(prev), length(prev))

  # Recover the parameters and, in particular, the reproduction number.
  nreal <- 200L
  obs        <- prev + stats::rnorm(length(prev), sd = 3)
  names(obs) <- paste0("d", seq_along(obs))
  prior <- cbind(
    beta  = stats::runif(nreal, 0.3, 0.9),
    sigma = stats::runif(nreal, 0.1, 0.4),
    gamma = stats::runif(nreal, 0.05, 0.2)
  )
  fit  <- pesto_ies_callback(fm, prior, obs, obs_sd = 3, noptmax = 10L,
                             verbose = FALSE)
  post <- colMeans(as.matrix(fit$par_ensemble[, -1L]))[names(truth_v)]

  r0_truth <- truth_v[["beta"]] / truth_v[["gamma"]]
  r0_post  <- post[["beta"]] / post[["gamma"]]
  expect_equal(r0_post, r0_truth, tolerance = 0.15)

  # The posterior-predictive mean curve fits the truth to within the noise
  # level (sd = 3). The graded quantity is E[g(theta)] -- the mean of the
  # simulated ensemble the driver returns -- not g(E[theta]). SEIR is
  # nonlinear, so once the posterior carries its proper spread the two differ
  # by Jensen's inequality: pushing the posterior *mean parameter vector*
  # through the model gives an RMSE of roughly 5--7 here while the predictive
  # mean sits below 2. Grading g(E[theta]) would only pass on a collapsed
  # ensemble.
  sim_post <- colMeans(as.matrix(fit$obs_ensemble[, -1L]))
  expect_lt(sqrt(mean((sim_post - prev)^2)), 3)
})

test_that("seir_forward_model rejects an infeasible seeding", {
  expect_error(seir_forward_model(times = c(0, 1), n_pop = 10, i0 = 10),
               "smaller than")
  expect_error(seir_forward_model(times = c(0, 1), n_pop = -1),
               "n_pop")
})

# Composition with the multi-fidelity stack -----------------------------

test_that("ODE templates compose into a multi-fidelity stack", {
  times <- seq(0, 60, by = 10)
  cheap <- crop_growth_forward_model(times = times, n_steps = 2L,
                                     fidelity = 0L)
  fine  <- crop_growth_forward_model(times = times, n_steps = 20L,
                                     fidelity = 1L)
  mf <- pesto_multifidelity_model(levels = list(cheap, fine),
                                  costs = c(1, 10))
  truth <- matrix(c(0.06, 1400, 20), nrow = 1L,
                  dimnames = list(NULL, c("r", "b_max", "b0")))
  lo <- as.numeric(pesto_evaluate(mf, truth, level = 0L))
  hi <- as.numeric(pesto_evaluate(mf, truth, level = 1L))
  expect_length(lo, length(times) - 1L)
  expect_equal(lo, hi, tolerance = 0.05 * max(hi))
})
