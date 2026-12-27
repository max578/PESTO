# test-obs-contract.R -- what the drivers accept as `obs`, how its names are
# matched to the model's, and what happens to members whose run failed.

.linear_problem <- function(nreal = 200L, nobs = 6L) {
  set.seed(1L)
  G <- matrix(rnorm(nobs * 3L), nobs, 3L)
  y <- drop(G %*% c(1, -0.5, 2)) + rnorm(nobs, sd = 0.05)
  onames <- paste0("o", seq_len(nobs))
  list(
    G = G, y = stats::setNames(y, onames), onames = onames,
    prior = matrix(rnorm(nreal * 3L), nreal, 3L,
                   dimnames = list(NULL, c("a", "b", "c"))),
    named = function(theta) {
      out <- theta %*% t(G)
      colnames(out) <- onames
      out
    }
  )
}

.par <- function(fit) as.matrix(fit$par_ensemble[, c("a", "b", "c")])

.drivers <- list(
  callback = function(f, p, obs, ...) {
    pesto_ies_callback(f, p$prior, obs, ..., verbose = FALSE, seed = 1L)
  },
  filter = function(f, p, obs, ...) {
    pesto_ies_filter(f, p$prior, obs, ..., windows = list(1:3, 4:6),
                     verbose = FALSE, seed = 1L)
  }
)

test_that("a missing or infinite observation is refused", {
  p <- .linear_problem()
  for (drv in .drivers) {
    for (value in c(NA, NaN, Inf)) {
      expect_error(drv(p$named, p, replace(p$y, 2L, value), 0.05),
                   "`obs` must hold finite numbers.*o2",
                   class = "pesto_input_error")
    }
  }
})

test_that("model output is matched to named observations by name", {
  p <- .linear_problem()
  shuffled <- function(theta) p$named(theta)[, c(4, 6, 1, 3, 2, 5)]
  sds <- seq(0.05, 0.1, length.out = 6L)
  for (drv in .drivers) {
    ref <- drv(p$named, p, p$y, sds)
    fit <- expect_no_warning(drv(shuffled, p, p$y, sds))
    expect_equal(.par(fit), .par(ref))
    expect_equal(fit$obs_ensemble, ref$obs_ensemble)
  }
})

test_that("reversing named `obs` leaves the estimate in place", {
  p <- .linear_problem()
  fit <- .drivers$callback(p$named, p, rev(p$y), 0.05)
  expect_equal(colMeans(.par(fit)), c(a = 1, b = -0.5, c = 2),
               tolerance = 0.1)
  expect_equal(names(fit$obs_target), rev(p$onames))
})

test_that("names are matched when realisations are evaluated one by one", {
  p <- .linear_problem()
  fm <- pesto_forward_model(
    function(theta) p$named(theta)[, 6:1, drop = FALSE], map_fn = lapply
  )
  vec <- pesto_forward_model(function(theta) p$named(theta)[1L, 6:1],
                             map_fn = lapply)
  ref <- .drivers$callback(p$named, p, p$y, 0.05)
  expect_equal(.par(.drivers$callback(fm, p, p$y, 0.05)), .par(ref))
  expect_equal(.par(.drivers$callback(vec, p, p$y, 0.05)), .par(ref))
})

test_that("a named `obs_sd` is matched to `obs` by name", {
  p <- .linear_problem()
  sds <- stats::setNames(seq(0.05, 0.5, length.out = 6L), p$onames)
  for (drv in .drivers) {
    expect_equal(.par(drv(p$named, p, p$y, rev(sds))),
                 .par(drv(p$named, p, p$y, sds)))
  }
})

test_that("names that differ give one warning and are read by position", {
  p <- .linear_problem()
  other <- stats::setNames(p$y, paste0("yield", 1:6))
  for (drv in .drivers) {
    n <- 0L
    fit <- withCallingHandlers(
      drv(p$named, p, other, 0.05),
      pesto_obs_names_warning = function(w) {
        n <<- n + 1L
        invokeRestart("muffleWarning")
      }
    )
    expect_equal(n, 1L)
    expect_equal(.par(fit), .par(drv(p$named, p, p$y, 0.05)))
  }
  unnamed <- function(theta) theta %*% t(p$G)
  expect_no_warning(.drivers$callback(unnamed, p, p$y, 0.05))
})

test_that("members that missed an update leave the ensemble", {
  p <- .linear_problem(nobs = 20L)
  bad <- order(p$prior[, 1L])[1:25]
  key <- p$prior[bad, 1L]
  failing <- function(theta) {
    out <- p$named(theta)
    out[theta[, 1L] %in% key, ] <- NA_real_
    out
  }
  clean <- pesto_ies_callback(p$named, p$prior, p$y, 0.1, verbose = FALSE,
                              seed = 1L)
  fits <- list(
    quote(pesto_ies_callback(failing, p$prior, p$y, 0.1, verbose = FALSE,
                             seed = 1L)),
    quote(pesto_ies_filter(failing, p$prior, p$y, 0.1, windows = list(1:20),
                           window_noptmax = 4L, verbose = FALSE, seed = 1L))
  )
  for (call in fits) {
    expect_warning(fit <- eval(call), "25 of 200",
                   class = "pesto_missed_update_warning")
    expect_equal(fit$missed_update, sort(bad))
    expect_identical(fit$par_ensemble$real_name,
                     paste0("real_", setdiff(1:200, bad)))
    expect_identical(fit$obs_ensemble$real_name, fit$par_ensemble$real_name)
    # The result is that of a prior without those members.
    call$prior_ensemble <- quote(p$prior[-bad, ])
    call[[3L]] <- NULL
    names(call)[2L] <- "forward_model"
    expect_equal(.par(eval(call)), .par(fit))
    ratio <- apply(.par(fit), 2L, stats::sd) / apply(.par(clean), 2L, stats::sd)
    expect_true(all(abs(ratio - 1) < 0.1))
  }
  expect_identical(clean$missed_update, integer(0))
})

test_that("one infinite model output is a failed run in both drivers", {
  p <- .linear_problem()
  for (drv in .drivers) {
    k <- 0L
    once <- function(theta) {
      k <<- k + 1L
      out <- p$named(theta)
      if (k == 1L) out[7L, 2L] <- Inf
      out
    }
    fit <- suppressWarnings(drv(once, p, p$y, 0.05),
                            classes = "pesto_missed_update_warning")
    expect_true(all(is.finite(.par(fit))))
    expect_equal(fit$n_failures, 1L)
    expect_equal(fit$missed_update, 7L)
    expect_false("real_7" %in% fit$par_ensemble$real_name)
    expect_equal(fit$n_forward_evals, 200L + 199L * (k - 1L))
  }
})

test_that("on_failure = \"stop\" stops on an infinite model output", {
  p <- .linear_problem()
  inf <- function(theta) replace(p$named(theta), 1L, Inf)
  expect_error(pesto_evaluate(as_forward_model(inf, on_failure = "stop"),
                              p$prior), "1 of 200")
})
