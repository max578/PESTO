# The compiled updates against the same formulas in dense linear algebra.

.kernel_inputs <- function(npar = 5L, nobs = 25L, nreal = 60L, seed = 104L) {
  set.seed(seed)
  centre <- function(m) m - rowMeans(m)
  list(par_diff = centre(matrix(rnorm(npar * nreal), npar)),
       obs_diff = centre(matrix(rnorm(nobs * nreal), nobs)),
       obs_resid = matrix(rnorm(nobs * nreal, sd = 0.5), nobs),
       obs_err = matrix(rnorm(nobs * nreal, sd = 0.5), nobs),
       par_resid = matrix(rnorm(npar * nreal, sd = 0.3), npar),
       weights = runif(nobs, 0.5, 2), nreal = nreal)
}

.dense_gain <- function(k, lambda) {
  d <- k$weights * k$obs_diff / sqrt(k$nreal - 1)
  a <- k$par_diff / sqrt(k$nreal - 1)
  a %*% t(d) %*% solve(tcrossprod(d) + (lambda + 1) * diag(nrow(d)))
}

.glm_args <- function(k, lambda, ...) {
  c(k[c("par_diff", "obs_diff", "obs_resid", "par_resid", "weights")],
    list(parcov_inv = seq_len(nrow(k$par_diff)), Am = matrix(0, 0, 0),
         cur_lam = lambda, eigthresh = 0), list(...))
}

test_that("the GLM kernels equal the dense gain", {
  k <- .kernel_inputs()
  exact <- -t(.dense_gain(k, 1.5) %*% (k$weights * k$obs_resid))

  expect_equal(do.call(ensemble_solution, .glm_args(k, 1.5)), exact)
  for (m in c("accelerate", "eigen")) {
    got <- do.call(ensemble_solution_adaptive,
                   .glm_args(k, 1.5, svd_method = m))
    expect_equal(got$upgrade, exact)
  }
})

test_that("the localised kernel tapers the dense gain", {
  k <- .kernel_inputs()
  rho <- matrix(runif(5L * 25L), 5L)
  got <- ensemble_solution_localised(k$par_diff, k$obs_diff, k$obs_resid,
                                     k$weights, rho, cur_lam = 1,
                                     eigthresh = 0)

  expect_equal(got, -t((rho * .dense_gain(k, 1)) %*%
                         (k$weights * k$obs_resid)))
})

test_that("the MDA kernel equals its dense form", {
  k <- .kernel_inputs()
  e <- k$obs_err - rowMeans(k$obs_err)
  gain <- tcrossprod(k$par_diff, k$obs_diff) %*%
    solve(tcrossprod(k$obs_diff) + 2 * tcrossprod(e))

  expect_equal(
    ensemble_solution_mda(k$par_diff, k$obs_diff, k$obs_resid, k$obs_err,
                          cur_lam = 2, eigthresh = 0),
    -t(gain %*% k$obs_resid)
  )
})

test_that("the prior term of the GLM kernel equals its dense form", {
  set.seed(5L)
  am <- matrix(rnorm(5L * 4L), 5L)
  # The kernel works in the space of the observation anomalies, which is all
  # of it here except the mean direction, where `a` is zero.
  k <- .kernel_inputs(nobs = 80L)
  a <- k$par_diff / sqrt(k$nreal - 1)
  d <- k$weights * k$obs_diff / sqrt(k$nreal - 1)
  prior_term <- a %*% solve(crossprod(d) + 2 * diag(k$nreal)) %*% t(a) %*%
    am %*% t(am) %*% k$par_resid
  args <- .glm_args(k, 1, iter = 2L)
  args$Am <- am
  args$eigthresh <- 1e-9
  with_prior <- do.call(ensemble_solution, c(args, use_approx = FALSE))
  without <- do.call(ensemble_solution, c(args, use_approx = TRUE))

  expect_equal(with_prior - without, -t(prior_term))
})

test_that("an ensemble with no output spread gets no MDA update", {
  k <- .kernel_inputs()
  got <- ensemble_solution_mda(k$par_diff, 0 * k$obs_diff, k$obs_resid,
                               k$obs_err)
  expect_identical(got, matrix(0, k$nreal, 5L))
})

test_that("use_prior_scaling warns and leaves the update unchanged", {
  k <- .kernel_inputs()
  plain <- do.call(ensemble_solution, .glm_args(k, 1))
  expect_warning(
    scaled <- do.call(ensemble_solution,
                      .glm_args(k, 1, use_prior_scaling = TRUE)),
    "use_prior_scaling"
  )
  expect_equal(scaled, plain)
  expect_warning(
    scaled <- do.call(ensemble_solution_adaptive,
                      .glm_args(k, 1, use_prior_scaling = TRUE)),
    "use_prior_scaling"
  )
  expect_equal(scaled$upgrade, plain)
})

test_that("the kernels refuse a truncation or damping with no meaning", {
  k <- .kernel_inputs()
  bad <- function(lambda, eigthresh) {
    args <- .glm_args(k, lambda)
    args$eigthresh <- eigthresh
    do.call(ensemble_solution, args)
  }
  expect_error(bad(1, 5), "`eigthresh`")
  expect_error(bad(1, -0.1), "`eigthresh`")
  expect_error(bad(-1, 0), "`cur_lam`")
})

test_that("the Gaspari-Cohn taper equals its published polynomials", {
  # Gaspari and Cohn (1999), eq. 4.10, with distances in units of the radius.
  z <- c(0, 0.1, 0.5, 1, 1.3, 1.8, 2, 2.5)
  near <- function(z) -z^5 / 4 + z^4 / 2 + 5 * z^3 / 8 - 5 * z^2 / 3 + 1
  far <- function(z) {
    z^5 / 12 - z^4 / 2 + 5 * z^3 / 8 + 5 * z^2 / 3 - 5 * z + 4 - 2 / (3 * z)
  }
  exact <- ifelse(z <= 1, near(z), ifelse(z < 2, far(pmax(z, 1)), 0))
  expect_equal(drop(gaspari_cohn(matrix(3 * z, 1L), radius = 3)), exact)
})

test_that("rsvd() and train_rff_surrogate() follow set.seed()", {
  set.seed(2L)
  a <- matrix(rnorm(200L * 80L), 200L)
  approx_d <- function(seed) {
    set.seed(seed)
    rsvd(a, k = 5L, p = 0L, q = 0L)$d
  }
  expect_identical(approx_d(1L), approx_d(1L))
  expect_false(identical(approx_d(1L), approx_d(2L)))

  x <- matrix(rnorm(60L), 20L)
  features <- function(seed) {
    set.seed(seed)
    train_rff_surrogate(x, x, n_features = 10L)$W
  }
  expect_identical(features(1L), features(1L))
  expect_false(identical(features(1L), features(2L)))
})
