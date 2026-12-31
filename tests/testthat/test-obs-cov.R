# Correlated observation errors, against the exact Gaussian posterior.

.oc_problem <- function(rho = 0.8, nobs = 8L, npar = 3L, nreal = 60L) {
  set.seed(17L)
  g <- matrix(rnorm(nobs * npar), nobs)
  s <- seq(0.3, 0.9, length.out = nobs)
  cov <- outer(s, s) * rho^abs(outer(seq_len(nobs), seq_len(nobs), "-"))
  names <- paste0("o", seq_len(nobs))
  dimnames(cov) <- list(names, names)
  y <- drop(g %*% c(1, -0.5, 0.8) + t(chol(cov)) %*% rnorm(nobs))
  list(fn = function(theta) theta %*% t(g), g = g, sd = s, cov = cov,
       obs = setNames(y, names), prior = matrix(rnorm(nreal * npar), nreal))
}

.oc_fit <- function(p, ...) {
  pesto_ies_callback(p$fn, p$prior, p$obs, verbose = FALSE, seed = 4L, ...)
}

.oc_values <- function(fit) {
  fit$runtime_seconds <- NULL
  fit
}

test_that("the posterior is the exact one under the given covariance", {
  p <- .oc_problem(nreal = 4000L)
  post <- as.matrix(.oc_fit(p, obs_cov = p$cov)$par_ensemble[, -1L])
  exact <- function(cov) {
    v <- solve(diag(3L) + t(p$g) %*% solve(cov, p$g))
    list(mean = drop(v %*% t(p$g) %*% solve(cov, p$obs)), cov = v)
  }
  want <- exact(p$cov)
  scale <- sqrt(diag(want$cov))
  expect_lt(max(abs(colMeans(post) - want$mean) / scale), 0.1)
  expect_lt(max(abs(cov(post) - want$cov) / outer(scale, scale)), 0.1)

  # The check can tell this posterior from the one without the correlation.
  wrong <- exact(diag(p$sd^2))
  expect_gt(max(abs(wrong$cov - want$cov) / outer(scale, scale)), 0.2)
})

test_that("a diagonal covariance gives exactly the result of `obs_sd`", {
  p <- .oc_problem()
  expect_identical(.oc_values(.oc_fit(p, obs_cov = diag(p$sd^2))),
                   .oc_values(.oc_fit(p, obs_sd = p$sd)))
})

test_that("phi and the noise follow the covariance", {
  p <- .oc_problem(nreal = 5000L)
  fit <- .oc_fit(p, obs_cov = p$cov, noptmax = 1L)
  r <- p$obs - p$fn(p$prior)[1L, ]
  expect_equal(fit$phi$phi[1L], drop(r %*% solve(p$cov, r)))
  expect_equal(unname(cov(t(fit$obs_perturbation$obs_noise))), unname(p$cov),
               tolerance = 0.1)
  expect_equal(unname(fit$obs_sd), p$sd)
})

test_that("a named covariance is put in the order of `obs`", {
  p <- .oc_problem()
  i <- c(3L, 1L, 2L, 8:4)
  expect_identical(.oc_values(.oc_fit(p, obs_cov = p$cov[i, i])),
                   .oc_values(.oc_fit(p, obs_cov = p$cov)))
  other <- p$cov
  dimnames(other) <- list(letters[1:8], letters[1:8])
  expect_warning(.oc_fit(p, obs_cov = other),
                 class = "pesto_obs_names_warning")
})

test_that("it works with the cross-fitted update and is recorded", {
  p <- .oc_problem(nreal = 12L)
  fit <- .oc_fit(p, obs_cov = p$cov, crossfit_folds = 4L)
  expect_true(all(is.finite(as.matrix(fit$par_ensemble[, -1L]))))
  record <- as_manifest(fit)@obs_perturbation
  expect_match(record$obs_cov_hash, "^sha256:")
  other <- .oc_fit(p, obs_cov = 1.1 * p$cov, crossfit_folds = 4L)
  expect_false(identical(as_manifest(other)@obs_perturbation$obs_cov_hash,
                         record$obs_cov_hash))
})

test_that("a covariance that cannot be used is refused", {
  p <- .oc_problem()
  refused <- "pesto_input_error"
  expect_error(.oc_fit(p, obs_cov = p$cov, obs_sd = 1), "not both",
               class = refused)
  expect_error(.oc_fit(p, obs_cov = p$cov[1:3, 1:3]), "8 x 8", class = refused)
  expect_error(.oc_fit(p, obs_cov = p$sd), "8 x 8", class = refused)
  expect_error(.oc_fit(p, obs_cov = replace(p$cov, 2L, NA)), "finite",
               class = refused)
  expect_error(.oc_fit(p, obs_cov = replace(p$cov, 2L, 0)), "symmetric",
               class = refused)
  expect_error(.oc_fit(p, obs_cov = matrix(1, 8L, 8L)), "positive definite",
               class = refused)
  expect_error(.oc_fit(p, obs_cov = diag(8L) * 0), "positive definite",
               class = refused)
  expect_error(.oc_fit(p, obs_cov = p$cov,
                       localisation = pesto_localisation("correlation")),
               "`localisation`", class = refused)
})
