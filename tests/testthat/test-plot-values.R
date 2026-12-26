# The numbers the plots draw, not only that they draw.

.phi_fit <- function() {
  set.seed(1L)
  g <- matrix(rnorm(18L), 6L)
  pesto_ies_callback(function(t) t %*% t(g), matrix(rnorm(180L), 60L),
                     drop(g %*% c(1, -0.5, 2)), obs_sd = 0.05, verbose = FALSE)
}

.drawn_mean <- function(p) {
  ggplot2::layer_data(p, length(p$layers))$y
}

test_that("plot_phi() draws the mean phi of a fit", {
  fit <- .phi_fit()
  mean_phi <- as.numeric(tapply(fit$phi$phi, fit$phi$iteration, mean))

  expect_equal(.drawn_mean(plot_phi(fit, log_scale = FALSE)), mean_phi)
  expect_equal(.drawn_mean(plot(fit, log_scale = FALSE)), mean_phi)
  expect_equal(.drawn_mean(plot_phi(fit$phi, log_scale = FALSE,
                                    show_reals = TRUE)), mean_phi)
})

test_that("filter and pestpp-ies results print and plot", {
  set.seed(1L)
  g <- matrix(rnorm(18L), 6L)
  fit <- pesto_ies_filter(function(t) t %*% t(g), matrix(rnorm(180L), 60L),
                          drop(g %*% c(1, -0.5, 2)), obs_sd = 0.05,
                          windows = list(1:3, 4:6), verbose = FALSE)
  expect_equal(.drawn_mean(plot(fit, log_scale = FALSE)),
               as.numeric(tapply(fit$phi$phi, fit$phi$window, mean)))
  expect_output(print(fit), "mean phi: .* over 2 step")

  pestpp <- structure(
    list(exit_code = 0L, runtime_seconds = 2,
         phi = data.table::data.table(iteration = 0:1, total_runs = c(5, 10),
                                      mean = c(9, 4), min = 1, max = 20),
         par_ensemble = data.table::data.table(real_name = 0:4, k = 1:5),
         obs_ensemble = data.table::data.table(real_name = 0:4, h = 1:5)),
    class = "pesto_ies_result"
  )
  expect_output(print(pestpp), "driver: pestpp-ies")
  expect_output(print(pestpp), "mean phi: 9 -> 4 over 2 step")
  expect_equal(.drawn_mean(plot(pestpp, log_scale = FALSE)), c(9, 4))
})

test_that("plot_identifiability() separates seen from unseen parameters", {
  set.seed(1L)
  j <- cbind(seen = rnorm(30L), unseen = 0, faint = 1e-6 * rnorm(30L))
  drawn <- function(...) {
    d <- plot_identifiability(jacobian = j, ...)$data
    setNames(d$identifiability, as.character(d$parameter))
  }
  got <- drawn()
  expect_equal(got[["seen"]], 1, tolerance = 1e-6)
  expect_lt(got[["unseen"]], 1e-6)
  expect_lt(got[["faint"]], 1e-6)
  expect_equal(drawn(n_sv = 2L)[["faint"]], 1, tolerance = 1e-6)
  expect_error(drawn(n_sv = 4L), "`n_sv`")
})

test_that("a rise in phi is not reported as convergence", {
  # phi rises at the second step because the model changes under the smoother.
  calls <- 0L
  drift <- function(theta) {
    calls <<- calls + 1L
    theta %*% diag(2L) + if (calls == 2L) 50 else 0
  }
  set.seed(1L)
  fit <- pesto_ies_callback(drift, matrix(rnorm(80L), 40L), c(1, 1),
                            obs_sd = 0.5, noptmax = 3L, phi_tol = 0.01,
                            verbose = FALSE)
  mean_phi <- vapply(fit$iterations, `[[`, numeric(1L), "mean_phi")
  expect_gt(mean_phi[2L], mean_phi[1L])
  expect_equal(fit$n_iterations, 3L)
  expect_false(fit$converged)
})
