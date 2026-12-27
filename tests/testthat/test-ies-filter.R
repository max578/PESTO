# Tests for the sequential (filter-mode) IES driver: recovery, the
# in-season tightening property, window validation, the iterated filter,
# multi-fidelity scheduling, failure tolerance, and manifest support.

filter_problem <- function(seed = 1L, npar = 3L, nobs = 9L, nreal = 80L) {
  set.seed(seed)
  G <- matrix(stats::rnorm(nobs * npar), nobs, npar)
  theta_true <- c(1.0, -0.5, 2.0)[seq_len(npar)]
  y <- as.numeric(G %*% theta_true) + stats::rnorm(nobs, sd = 0.05)
  names(y) <- paste0("o", seq_len(nobs))
  prior <- matrix(stats::rnorm(nreal * npar), nreal, npar,
                  dimnames = list(NULL, paste0("p", seq_len(npar))))
  list(G = G, fn = function(theta) theta %*% t(G), obs = y,
       prior = prior, theta_true = theta_true)
}

test_that("filter recovers the truth across windows", {
  p <- filter_problem()
  fit <- pesto_ies_filter(p$fn, p$prior, p$obs, obs_sd = 0.05,
                          windows = list(1:3, 4:6, 7:9), verbose = FALSE)
  est <- unname(colMeans(as.matrix(fit$par_ensemble[, -1L])))
  expect_equal(est, p$theta_true, tolerance = 0.1)
  expect_s3_class(fit, "pesto_ies_filter_result")
  expect_s3_class(fit, "pesto_ies_result")
  expect_length(fit$windows, 3L)
})

test_that("posterior sd tightens as windows accrue", {
  p <- filter_problem()
  fit <- pesto_ies_filter(p$fn, p$prior, p$obs, obs_sd = 0.05,
                          windows = list(1:3, 4:6, 7:9), verbose = FALSE)
  sd_trace <- vapply(fit$windows, function(w) mean(w$par_sd), numeric(1))
  # Non-increasing: each window assimilates more, never widening.
  expect_true(all(diff(sd_trace) <= 1e-8))
  # And it genuinely shrinks from first to last.
  expect_lt(sd_trace[length(sd_trace)], sd_trace[1L])
})

test_that("windows are validated (range, disjointness, type)", {
  p <- filter_problem(nobs = 6L, npar = 2L)
  args <- list(forward_model = p$fn, prior_ensemble = p$prior,
               obs = p$obs, obs_sd = 0.05, verbose = FALSE)
  expect_error(do.call(pesto_ies_filter, c(args, list(windows = 1:3))),
               "list")
  expect_error(
    do.call(pesto_ies_filter, c(args, list(windows = list(1:3, 4:9)))),
    "in \\[1, 6\\]"
  )
  expect_error(
    do.call(pesto_ies_filter, c(args, list(windows = list(1:3, 3:5)))),
    "disjoint"
  )
  expect_error(
    do.call(pesto_ies_filter, c(args, list(windows = list(c(1L, 1L, 2L))))),
    "duplicate"
  )
})

test_that("iterated filter (window_noptmax > 1) runs and recovers", {
  p <- filter_problem()
  fit <- pesto_ies_filter(p$fn, p$prior, p$obs, obs_sd = 0.05,
                          windows = list(1:5, 6:9), window_noptmax = 3L,
                          verbose = FALSE)
  est <- unname(colMeans(as.matrix(fit$par_ensemble[, -1L])))
  expect_equal(est, p$theta_true, tolerance = 0.1)
})

test_that("multi-fidelity filter records provenance and honours schedule", {
  p <- filter_problem()
  cheap <- function(theta) theta %*% t(p$G) + 0.3
  mf <- pesto_multifidelity_model(
    levels = list(
      pesto_forward_model(fn = cheap, n_obs = 9L, fidelity = 0L),
      pesto_forward_model(fn = p$fn,  n_obs = 9L, fidelity = 1L)
    ),
    costs = c(1, 20)
  )
  expect_warning(
    fit <- pesto_ies_filter(mf, p$prior, p$obs, obs_sd = 0.05,
                            windows = list(1:3, 4:6, 7:9),
                            fidelity_schedule = c(0L, 1L, 1L), verbose = FALSE),
    class = "pesto_low_fidelity_warning"
  )
  expect_identical(fit$fidelity$type, "multifidelity")
  expect_identical(fit$fidelity$schedule, c(0L, 1L, 1L))
  expect_identical(fit$fidelity$final_level, 1L)
})

test_that("on_failure='na' tolerates failed realisations", {
  p <- filter_problem()
  first <- as.matrix(p$prior)[1L, 1L]
  flaky <- function(theta) {
    r <- theta %*% t(p$G)
    r[theta[, 1L] == first, ] <- NA
    r
  }
  expect_warning(
    fit <- pesto_ies_filter(flaky, p$prior, p$obs, obs_sd = 0.05,
                            windows = list(1:4, 5:9), on_failure = "na",
                            verbose = FALSE),
    class = "pesto_missed_update_warning"
  )
  expect_equal(fit$missed_update, 1L)
  expect_gt(fit$failure_rate, 0)
  expect_identical(vapply(fit$windows, function(w) w$n_failures, 1L),
                   c(1L, 0L))
  expect_identical(nrow(fit$par_ensemble), nrow(p$prior) - 1L)
})

test_that("a filter result becomes an ies_filter manifest that verifies", {
  skip_if_not_installed("yaml")
  p <- filter_problem()
  fit <- pesto_ies_filter(p$fn, p$prior, p$obs, obs_sd = 0.05,
                          windows = list(1:3, 4:6, 7:9), verbose = FALSE)
  m <- as_manifest(fit, run_id = "filt_rt")
  expect_identical(m@method, "ies_filter")
  dir <- tempfile("filt_manifest_"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  yaml_path <- file.path(dir, "m.yaml")
  write_manifest(m, yaml_path)
  back <- read_manifest(yaml_path)
  expect_identical(back@method, "ies_filter")
  expect_true(isTRUE(verify_manifest(back)$ok))
})

test_that("distance localisation uses each window's own observations", {
  p <- filter_problem()
  windows <- list(1:4, 5:9)
  # Window 1 is near every parameter, window 2 beyond the taper's reach.
  distances <- cbind(matrix(0, 3L, 4L), matrix(100, 3L, 5L))
  loc <- pesto_localisation("distance", radius = 2, distances = distances)
  fit <- pesto_ies_filter(p$fn, p$prior, p$obs, obs_sd = 0.05,
                          windows = windows, localisation = loc,
                          verbose = FALSE, seed = 1L)
  expect_false(isTRUE(all.equal(fit$windows[[1L]]$par_mean,
                                colMeans(p$prior))))
  expect_equal(fit$windows[[2L]]$par_mean, fit$windows[[1L]]$par_mean)

  # The same geometry as coordinates gives the same fit.
  loc_xy <- pesto_localisation("distance", radius = 2,
                               par_coords = matrix(0, 3L, 1L),
                               obs_coords = matrix(rep(c(0, 100), c(4L, 5L))))
  fit_xy <- pesto_ies_filter(p$fn, p$prior, p$obs, obs_sd = 0.05,
                             windows = windows, localisation = loc_xy,
                             verbose = FALSE, seed = 1L)
  expect_equal(fit_xy$par_ensemble, fit$par_ensemble)
})

test_that("a reordered single window keeps its distances aligned", {
  p <- filter_problem()
  distances <- matrix(seq(0, 5, length.out = 27L), 3L, 9L)
  idx <- 9:1
  run <- function(obs, fn, distances, window) {
    pesto_ies_filter(fn, p$prior, obs, obs_sd = 0.05, windows = list(window),
                     localisation = pesto_localisation("distance", radius = 2,
                                                       distances = distances),
                     verbose = FALSE, seed = 1L)$par_ensemble
  }
  expect_equal(
    run(p$obs, p$fn, distances, idx),
    run(p$obs[idx], function(theta) p$fn(theta)[, idx], distances[, idx], 1:9)
  )
})

test_that("a prior with missing or infinite values is refused", {
  p <- filter_problem()
  for (value in c(NA, Inf)) {
    prior <- p$prior
    prior[3L, 1L] <- value
    expect_error(
      pesto_ies_filter(p$fn, prior, p$obs, obs_sd = 0.05,
                       windows = list(1:4, 5:9), verbose = FALSE),
      "must hold finite numbers (see realisation 3)", fixed = TRUE
    )
    expect_error(
      pesto_ies_callback(p$fn, prior, p$obs, obs_sd = 0.05, verbose = FALSE),
      "must hold finite numbers (see realisation 3)", fixed = TRUE
    )
  }
})

test_that("a refused input raises an error of class pesto_input_error", {
  p <- filter_problem()
  bad_prior <- p$prior
  bad_prior[3L, 1L] <- NA
  refused <- function(prior = p$prior, obs_sd = 0.05,
                      windows = list(1:4, 5:9)) {
    expect_error(
      pesto_ies_filter(p$fn, prior, p$obs, obs_sd = obs_sd, windows = windows,
                       verbose = FALSE),
      class = "pesto_input_error"
    )
  }
  refused(prior = bad_prior)
  refused(prior = p$prior[1L, , drop = FALSE])
  refused(obs_sd = 0)
  refused(obs_sd = NA)
  refused(obs_sd = c(NA, rep(0.05, length(p$obs) - 1L)))
  refused(windows = list())
  refused(windows = list(integer(0)))
  refused(windows = list(c(1L, 1L)))
  refused(windows = list(1:4, 4:9))

  refused_batch <- function(prior = p$prior, obs_sd = 0.05) {
    expect_error(
      pesto_ies_callback(p$fn, prior, p$obs, obs_sd = obs_sd, verbose = FALSE),
      class = "pesto_input_error"
    )
  }
  refused_batch(prior = bad_prior)
  refused_batch(prior = p$prior[1L, , drop = FALSE])
  refused_batch(obs_sd = -1)
  refused_batch(obs_sd = NA)
  refused_batch(obs_sd = c(NaN, rep(0.05, length(p$obs) - 1L)))
})

test_that("the returned outputs are those of the highest fidelity level", {
  set.seed(8L)
  g <- matrix(rnorm(12L), 4L)
  full <- function(theta) theta %*% t(g)
  mf <- pesto_multifidelity_model(list(function(theta) full(theta) + 1, full))
  fit <- suppressWarnings(
    pesto_ies_filter(mf, matrix(rnorm(120L), 40L), rep(0, 4L), obs_sd = 1,
                     windows = list(1:2, 3:4), fidelity_schedule = c(1L, 0L),
                     verbose = FALSE),
    classes = "pesto_low_fidelity_warning"
  )
  expect_equal(unname(as.matrix(fit$obs_ensemble[, -1L])),
               unname(full(as.matrix(fit$par_ensemble[, -1L]))))
})
