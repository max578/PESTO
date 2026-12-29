# The cross-fitted update: each fold is corrected with a gain estimated from the
# realisations outside it.

.cf_problem <- function(npar = 4L, nreal = 12L, nobs = 9L, seed = 5L) {
  set.seed(seed)
  g <- matrix(rnorm(nobs * npar), nobs)
  list(fn = function(theta) theta %*% t(g), g = g, sd = 0.5,
       obs = drop(g %*% rnorm(npar)) + rnorm(nobs, sd = 0.5),
       prior = matrix(rnorm(nreal * npar), nreal))
}

.cf_fit <- function(p, ..., folds = 5L) {
  suppressWarnings(
    pesto_ies_callback(p$fn, p$prior, p$obs, obs_sd = p$sd, verbose = FALSE,
                       crossfit_folds = folds, ...),
    classes = "pesto_small_ensemble_warning"
  )
}

# The update written out from its definition, with covariances and solve().
.cf_by_hand <- function(par, sim, obs, noise, sd, alpha, folds,
                        everyone = FALSE) {
  out <- par
  for (j in seq_len(nrow(par))) {
    rest <- everyone | folds != folds[j]
    gain <- cov(par[rest, ], sim[rest, ]) %*%
      solve(cov(sim[rest, ]) + alpha * diag(sd^2, ncol(sim)))
    out[j, ] <- par[j, ] + drop(gain %*% (obs + noise[, j] - sim[j, ]))
  }
  out
}

test_that("each fold is updated with the gain of the other realisations", {
  for (k in c(2L, 5L, 13L)) {
    p <- .cf_problem(nreal = 13L)
    fit <- .cf_fit(p, folds = k, noptmax = 1L, seed = 8L)
    set.seed(8L)
    folds <- sample(rep_len(seq_len(k), 13L))
    want <- .cf_by_hand(p$prior, p$fn(p$prior), p$obs,
                        fit$obs_perturbation$obs_noise, p$sd, 1, folds)
    got <- as.matrix(fit$par_ensemble[, -1L])
    expect_equal(unname(got), want, tolerance = 1e-8)

    # The check sees a gain that uses the realisation it corrects.
    own <- .cf_by_hand(p$prior, p$fn(p$prior), p$obs,
                       fit$obs_perturbation$obs_noise, p$sd, 1, folds,
                       everyone = TRUE)
    expect_gt(max(abs(unname(got) - own)), 1e-3)
  }
})

test_that("the ordinary update does not change when the option is off", {
  p <- .cf_problem(nreal = 60L)
  run <- function(...) {
    pesto_ies_callback(p$fn, p$prior, p$obs, obs_sd = p$sd, seed = 3L,
                       verbose = FALSE, ...)
  }
  plain <- run()
  off <- run(crossfit_folds = NULL)
  plain$runtime_seconds <- off$runtime_seconds <- NULL
  expect_identical(plain, off)
  expect_false("crossfit_folds" %in% names(plain$obs_perturbation))
})

test_that("a small cross-fitted ensemble keeps the spread it should have", {
  # Mean posterior variance over 60 linear problems, relative to the exact one.
  ratio <- vapply(seq_len(60L), function(s) {
    p <- .cf_problem(npar = 6L, nreal = 18L, nobs = 12L, seed = s)
    exact <- diag(solve(diag(6L) + crossprod(p$g) / p$sd^2))
    spread <- function(folds) {
      e <- .cf_fit(p, folds = folds, seed = s)$par_ensemble
      mean(apply(as.matrix(e[, -1L]), 2L, var) / exact)
    }
    c(spread(NULL), spread(5L))
  }, numeric(2L))
  expect_lt(median(ratio[1L, ]), 0.85)
  expect_gt(median(ratio[2L, ]), 0.9)
})

test_that("a failed run leaves the cross-fitted ensemble", {
  p <- .cf_problem()
  model <- p$fn
  p$fn <- function(theta) {
    out <- model(theta)
    out[theta[, 1L] == p$prior[3L, 1L], ] <- Inf
    out
  }
  expect_warning(fit <- .cf_fit(p, seed = 1L),
                 class = "pesto_missed_update_warning")
  expect_identical(fit$missed_update, 3L)
  expect_identical(nrow(fit$par_ensemble), 11L)
  expect_true(all(is.finite(as.matrix(fit$par_ensemble[, -1L]))))

  # Fewer realisations than folds: each becomes its own fold.
  few <- p
  few$fn <- function(theta) {
    out <- model(theta)
    out[theta[, 1L] %in% p$prior[-(1:4), 1L], ] <- NA
    out
  }
  expect_identical(nrow(suppressWarnings(.cf_fit(few))$par_ensemble), 4L)

  # Two left cannot be cross-fitted, though the ordinary update takes them.
  two <- p
  two$fn <- function(theta) {
    out <- model(theta)
    out[theta[, 1L] %in% p$prior[-(1:2), 1L], ] <- NA
    out
  }
  gone <- .cf_fit(two)
  expect_s3_class(gone, "pesto_abstention")
  expect_match(gone$detail, "too few to cross-fit")
  expect_s3_class(suppressWarnings(.cf_fit(two, folds = NULL)),
                  "pesto_ies_result")
})

test_that("folds that cannot be used are refused", {
  p <- .cf_problem()
  for (bad in list(1L, 13L, 2.5, NA, c(2L, 3L), "5")) {
    expect_error(.cf_fit(p, folds = bad), "`crossfit_folds`",
                 class = "pesto_input_error")
  }
  p$prior <- p$prior[1:3, ]
  expect_error(.cf_fit(p, folds = 2L), "outside every fold",
               class = "pesto_input_error")
  expect_s3_class(.cf_fit(p, folds = 3L), "pesto_ies_result")
})

test_that("the option is not combined with what it was not tested with", {
  p <- .cf_problem()
  refused <- "pesto_input_error"
  expect_error(.cf_fit(p, inflation = pesto_inflation("rtps")), "`inflation`",
               class = refused)
  expect_error(
    .cf_fit(p, localisation = pesto_localisation("correlation")),
    "`localisation`", class = refused
  )
  expect_error(.cf_fit(p, obs_perturbation = "none"), "`obs_perturbation",
               class = refused)
  expect_s3_class(.cf_fit(p, inflation = pesto_inflation("none")),
                  "pesto_ies_result")
})

test_that("the size warning follows the update that is used", {
  small <- "pesto_small_ensemble_warning"
  run <- function(nreal, folds) {
    p <- .cf_problem(npar = 4L, nreal = nreal)
    pesto_ies_callback(p$fn, p$prior, p$obs, obs_sd = p$sd, verbose = FALSE,
                       crossfit_folds = folds)
  }
  expect_warning(run(9L, 5L), "at least 10 \\(2.5 per", class = small)
  expect_no_warning(run(10L, 5L))
  expect_warning(run(10L, NULL), "at least 40 \\(10 per", class = small)
})

test_that("a manifest records the folds", {
  fit <- .cf_fit(.cf_problem(), seed = 2L)
  m <- as_manifest(fit)
  expect_identical(m@obs_perturbation$crossfit_folds, 5L)
  file <- tempfile(fileext = ".yaml")
  write_manifest(m, file)
  back <- read_manifest(file)
  expect_equal(back@obs_perturbation$crossfit_folds, 5L)
  expect_no_error(verify_manifest(back))
})

test_that("the held-out kernel refuses inputs that do not fit together", {
  set.seed(1L)
  a <- matrix(rnorm(24L), 4L)
  s <- matrix(rnorm(60L), 10L)
  r <- matrix(rnorm(20L), 10L)
  k <- PESTO:::.ensemble_solution_held_out
  w <- rep(1, 10L)
  expect_identical(dim(k(a, s, r, w, 0, 1e-6)), c(2L, 4L))
  expect_error(k(a[, 1:5], s, r, w, 0, 1e-6), "`obs_diff`")
  expect_error(k(a, s, r[1:3, ], w, 0, 1e-6), "`obs_resid`")
  expect_error(k(a, s, replace(r, 2L, NaN), w, 0, 1e-6), "`obs_resid`")
  expect_error(k(a, s, r, w[1:4], 0, 1e-6), "`weights`")
  expect_error(k(a, s, r, w, -2, 1e-6), "`cur_lam`")
})
