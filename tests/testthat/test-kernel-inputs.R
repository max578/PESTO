# test-kernel-inputs.R -- every compiled export checks the shape, size and
# finiteness of its inputs. Each refused call below ended the R session or
# returned numbers read from outside its inputs before 0.12.1.

np <- 4L
no <- 12L
nr <- 20L
set.seed(1L)
A <- matrix(rnorm(np * nr), np, nr)
S <- matrix(rnorm(no * nr), no, nr)
R <- matrix(rnorm(no * nr), no, nr)
w <- rep(1, no)
pc <- rep(1, np)
Am <- matrix(0, 0, 0)
X <- matrix(rnorm(60), 30, 2)
Y <- cbind(sin(X[, 1]), X[, 2]^2)

test_that("the update kernels refuse inputs that do not fit together", {
  for (f in list(ensemble_solution, ensemble_solution_adaptive)) {
    expect_error(f(A, S, R, A, w[1:5], pc, Am, 1), "`weights`")
    expect_error(f(A, S, R, A, rep(1, 5000), pc, Am, 1), "`weights`")
    expect_error(f(A, S, R[1:3, ], A, w, pc, Am, 1), "`obs_resid`")
    expect_error(f(A, S, R[, 1:5], A, w, pc, Am, 1), "`obs_resid`")
    expect_error(f(A[, 1:7], S, R, A, w, pc, Am, 1), "`obs_diff`")
    expect_error(f(A, S, R, A[1:2, ], w, pc, Am, 1), "`par_resid`")
    expect_error(f(A, S, R, A, w, pc[1:2], Am, 1), "`parcov_inv`")
    expect_error(f(A, S, R, A, w, pc, matrix(1, 2, 3), 1,
                   use_approx = FALSE, iter = 2L), "`Am`")
    expect_error(f(A[, 1, drop = FALSE], S[, 1, drop = FALSE],
                   R[, 1, drop = FALSE], A[, 1, drop = FALSE], w, pc, Am, 1),
                 "at least 2 columns")
    expect_error(f(A[, 0], S[, 0], R[, 0], A[, 0], w, pc, Am, 1),
                 "at least 2 columns")
    expect_error(f(A, S[0, ], R[0, ], A, numeric(0), pc, Am, 1),
                 "at least 1 row")
    expect_error(f(A, replace(S, 5, NA), R, A, w, pc, Am, 1),
                 "`obs_diff`.*finite")
    expect_error(f(A, S, replace(R, 5, Inf), A, w, pc, Am, 1),
                 "`obs_resid`.*finite")
    expect_error(f(A, S, R, A, w, pc, Am, NA_real_), "`cur_lam`.*finite")
  }
})

test_that("the MDA and localised kernels refuse the same faults", {
  expect_error(ensemble_solution_mda(A, S, R, R[1:3, 1:4], 1), "`obs_err`")
  expect_error(ensemble_solution_mda(A, S, R[1:3, ], R, 1), "`obs_resid`")
  expect_error(ensemble_solution_mda(A[, 1:7], S, R, R, 1), "`obs_diff`")
  expect_error(ensemble_solution_mda(A[, 0], S[, 0], R[, 0], R[, 0], 1),
               "at least 2 columns")

  rho <- matrix(1, np, no)
  expect_error(ensemble_solution_localised(A, S, R, w[1:3], rho, 1),
               "`weights`")
  expect_error(ensemble_solution_localised(A, S, R[1:3, ], w, rho, 1),
               "`obs_resid`")
  expect_error(ensemble_solution_localised(A[, 1:7], S, R, w, rho, 1),
               "`obs_diff`")
  expect_error(ensemble_solution_localised(A, S, R, w, rho * NaN, 1),
               "`rho`.*finite")
})

test_that("compute_phi() refuses weights of another length", {
  expect_error(compute_phi(R, w[1:3]), "`weights`")
  expect_error(compute_phi(R, rep(1, 5000)), "`weights`")
  expect_true(is.na(compute_phi(replace(R, 1, NA), w)[1L]))
})

test_that("the decompositions refuse impossible ranks and empty input", {
  expect_error(rsvd(S, k = 50L), "`k`")
  expect_error(rsvd(S, k = 0L), "`k`")
  expect_error(rsvd(S, k = -3L), "`k`")
  expect_error(rsvd(S, k = 3L, p = -20L), "`p`")
  expect_error(rsvd(S, k = 3L, q = -1L), "`q`")
  expect_length(rsvd(S, k = 3L, p = .Machine$integer.max)$d, 3L)
  for (f in list(accelerate_svd, adaptive_svd,
                 function(x) adaptive_svd(x, method = "eigen"),
                 function(x) rsvd(x, k = 3L))) {
    expect_error(f(S[0, ]), "at least 1 row")
    expect_error(f(S[, 0]), "at least 1 column")
    expect_error(f(replace(S, 1, NaN)), "`A`.*finite")
  }
})

test_that("the localisation and dispersion helpers refuse bad input", {
  expect_error(correlation_localisation(A, S[0, ]), "at least 1 row")
  expect_error(correlation_localisation(A[0, ], S), "at least 1 row")
  expect_error(correlation_localisation(A, replace(S, 1, NaN)),
               "`obs_diff`.*finite")
  expect_error(correlation_localisation(A, S, threshold = NaN), "`threshold`")
  expect_error(correlation_localisation(A, S, quantile = NaN), "`quantile`")
  expect_error(ensemble_spread_ess(replace(A, 1, NaN)), "`par_diff`.*finite")
  expect_error(ensemble_spread_ess(A[0, ]), "at least 1 row")
  expect_error(gaspari_cohn(matrix(1), NaN), "`radius`")
  expect_error(gaspari_cohn(matrix(c(0, NaN)), 1), "`distances`")
  expect_equal(gaspari_cohn(matrix(c(0, Inf)), 1), matrix(c(1, 0)))
})

test_that("the surrogates refuse mismatched or empty training data", {
  for (f in list(train_gp_surrogate, train_rff_surrogate)) {
    expect_error(f(X[1, , drop = FALSE], Y[1, , drop = FALSE]), "at least 2")
    expect_error(f(X[0, ], Y[0, ]), "at least 1 row")
    expect_error(f(X, Y[1:10, ]), "`Y_train`")
    expect_error(f(replace(X, 1, NA), Y), "`X_train`.*finite")
    expect_error(f(X, replace(Y, 1, NA)), "`Y_train`.*finite")
  }
  expect_error(train_rff_surrogate(X, Y, n_features = 0L), "`n_features`")
  expect_error(train_rff_surrogate(X, Y, n_features = -5L), "`n_features`")

  gp <- train_gp_surrogate(X, Y)
  rff <- train_rff_surrogate(X, Y)
  for (new in list(X[, 1, drop = FALSE], cbind(X, X))) {
    expect_error(predict_gp_surrogate(gp, new), "`X_new`")
    expect_error(predict_rff_surrogate(rff, new), "`X_new`")
  }
  gp$alpha <- gp$alpha[1:3, ]
  rff$alpha <- rff$alpha[1:3, ]
  expect_error(predict_gp_surrogate(gp, X), "`gp`")
  expect_error(predict_rff_surrogate(rff, X), "`rff`")
})

test_that("one training point is accepted with given hyperparameters", {
  gp <- train_gp_surrogate(X[1, , drop = FALSE], Y[1, , drop = FALSE],
                           length_scale = 1, signal_var = 1)
  expect_equal(gp$n_train, 1L)
})

test_that("the ensemble-level helpers refuse mismatched input", {
  y <- rep(0, no)
  expect_error(surrogate_ensemble_update(t(A), t(S), y, w[1:2], pc),
               "`weights`")
  expect_error(surrogate_ensemble_update(t(A), t(S), y[1:3], w, pc),
               "`obs_target`")
  expect_error(surrogate_ensemble_update(t(A), t(S)[1:9, ], y, w, pc),
               "`obs_ensemble`")
  expect_error(surrogate_ensemble_update(t(A), t(S), y, w, pc[1]),
               "`parcov_inv`")

  expect_error(adaptive_ensemble_size(numeric(0), 50L), "`phi_values`")
  expect_error(adaptive_ensemble_size(5, 50L), "`phi_values`")
  expect_error(adaptive_ensemble_size(c(1, NaN, 3), 50L), "`phi_values`")
  expect_error(adaptive_ensemble_size(c(1, 2, 3), -7L), "`current_size`")
  expect_error(adaptive_ensemble_size(c(1, 2), 5L, min_size = 9L,
                                      max_size = 3L), "`max_size`")
})
