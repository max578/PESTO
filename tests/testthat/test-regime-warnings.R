# Runs that finish but whose spread, or whose arguments, mislead.

.lin <- function(npar, nreal, nobs = 20L, sd = 0.5) {
  set.seed(11L)
  g <- matrix(rnorm(nobs * npar), nobs)
  list(fn = function(theta) theta %*% t(g), sd = sd, nobs = nobs,
       obs = setNames(drop(g %*% rnorm(npar)) + rnorm(nobs, sd = sd),
                      paste0("o", seq_len(nobs))),
       prior = matrix(rnorm(nreal * npar), nreal))
}

.run <- function(p, ...) {
  pesto_ies_callback(p$fn, p$prior, p$obs, obs_sd = p$sd, verbose = FALSE, ...)
}

.run_filter <- function(p, ...) {
  pesto_ies_filter(p$fn, p$prior, p$obs, obs_sd = p$sd,
                   windows = list(1:10, 11:20), verbose = FALSE, ...)
}

test_that("fewer than ten realisations per parameter gives a warning", {
  small <- .lin(20L, 50L)
  expect_warning(.run(small), class = "pesto_small_ensemble_warning")
  expect_warning(.run_filter(small), class = "pesto_small_ensemble_warning")

  enough <- .lin(5L, 100L)
  expect_no_warning(.run(enough))
  expect_no_warning(.run_filter(enough))
})

test_that("only parameters that vary count, and only for a posterior spread", {
  p <- .lin(12L, 60L)
  p$prior[, 7:12] <- 1
  expect_no_warning(.run(p))
  expect_no_warning(.run(.lin(20L, 50L), obs_perturbation = "none"))
})

test_that("a schedule that assimilates a cheap level gives a warning", {
  p <- .lin(3L, 60L)
  mf <- pesto_multifidelity_model(list(function(t) p$fn(t) + 0.5, p$fn))
  low <- "pesto_low_fidelity_warning"
  run <- function(...) {
    pesto_ies_callback(mf, p$prior, p$obs, obs_sd = p$sd, verbose = FALSE, ...)
  }
  expect_warning(run(fidelity_schedule = c(0L, 0L, 0L, 1L)), class = low)
  expect_warning(
    pesto_ies_filter(mf, p$prior, p$obs, obs_sd = p$sd, verbose = FALSE,
                     windows = list(1:10, 11:20), fidelity_schedule = 0:1),
    class = low
  )
  expect_no_warning(run())
  expect_no_warning(run(fidelity_schedule = 1L))
})

test_that("arguments that change nothing give a deprecation warning", {
  p <- .lin(3L, 60L)
  for (f in list(.run, .run_filter)) {
    plain <- f(p, seed = 1L)$par_ensemble
    expect_warning(a <- f(p, seed = 1L, parcov = c(1, 2, 3)), "`parcov`",
                   class = "deprecatedWarning")
    expect_warning(b <- f(p, seed = 1L, use_approx = FALSE), "`use_approx",
                   class = "deprecatedWarning")
    expect_identical(a$par_ensemble, plain)
    expect_identical(b$par_ensemble, plain)
    expect_no_warning(f(p, use_approx = TRUE))
  }
})

test_that("both drivers refuse control values that cannot be used as given", {
  p <- .lin(3L, 60L)
  refused <- "pesto_input_error"
  for (f in list(.run, .run_filter)) {
    expect_error(f(p, eigthresh = 5), "`eigthresh`", class = refused)
    expect_error(f(p, lambda = -1, obs_perturbation = "none"), "`lambda`",
                 class = refused)
    expect_error(f(p, seed = 1.7), "`seed`")
  }
  expect_error(.run(p, noptmax = 2.9), "`noptmax`")
  expect_error(.run_filter(p, window_noptmax = 1.5), "`window_noptmax`")
})

test_that("an abstention says why the model runs failed", {
  p <- .lin(3L, 60L)
  p$fn <- function(theta) stop("no weather file")
  expect_match(.run(p)$detail, "no weather file")
  expect_match(.run_filter(p)$detail, "no weather file")

  p$fn <- function(theta) theta[, 1:2, drop = FALSE]
  expect_match(.run(p)$detail, "returned 2 values; 20 were expected")
})

test_that("RTPS relaxes to the prior spread by the published formula", {
  # Whitaker and Hamill (2012), eq. 2: sd_new = sd_a + alpha (sd_b - sd_a).
  set.seed(3L)
  before <- matrix(rnorm(300L, sd = 2), 100L)
  after <- sweep(matrix(rnorm(300L), 100L), 2L, c(0.5, 1, 1.5), `*`)
  sd_b <- apply(before, 2L, sd)
  sd_a <- apply(after, 2L, sd)
  got <- PESTO:::.apply_inflation(after, before,
                                  pesto_inflation("rtps", alpha = 0.3))
  expect_equal(apply(got$par, 2L, sd), sd_a + 0.3 * (sd_b - sd_a))
  expect_equal(colMeans(got$par), colMeans(after))
})

test_that("adaptive inflation lifts the mean retention to its floor", {
  set.seed(4L)
  before <- matrix(rnorm(300L), 100L)
  after <- 0.2 * before
  got <- PESTO:::.apply_inflation(
    after, before, pesto_inflation("adaptive", retention_floor = 0.6)
  )
  expect_equal(got$factor, 3)
  expect_equal(apply(got$par, 2L, sd), 0.6 * apply(before, 2L, sd))
})

test_that("the filter uses each window's own observation error", {
  for (window_sd in list(c(0.1, 2), c(2, 0.1))) {
    set.seed(21L)
    g <- matrix(rnorm(24L), 8L)
    s <- rep(window_sd, each = 4L)
    y <- drop(g %*% c(1, -0.5, 2)) + rnorm(8L, sd = s)
    prior <- matrix(rnorm(3L * 6000L), 6000L)
    fit <- pesto_ies_filter(function(t) t %*% t(g), prior, y, obs_sd = s,
                            windows = list(1:4, 5:8), seed = 1L,
                            verbose = FALSE)
    post <- as.matrix(fit$par_ensemble[, -1L])
    exact_cov <- solve(diag(3L) + crossprod(g / s))
    exact_mean <- drop(exact_cov %*% crossprod(g / s^2, y))
    exact_sd <- sqrt(diag(exact_cov))

    expect_equal(unname(apply(post, 2L, sd)) / exact_sd, rep(1, 3L),
                 tolerance = 0.05)
    expect_lt(max(abs(colMeans(post) - exact_mean) / exact_sd), 0.1)
  }
})
