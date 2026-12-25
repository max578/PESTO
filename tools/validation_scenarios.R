# Compute every scenario of inst/validation/scenarios.yaml.
#
#   Rscript tools/validation_scenarios.R [id ...]
#
# Run from the package root with PESTO installed. Each scenario writes
# inst/validation/results/<id>.csv: quantity, value (PESTO) and oracle. No
# oracle calls PESTO. It is a closed form, the same quantity in dense linear
# algebra, or another program's answer.

library(PESTO)
out_dir <- file.path("inst", "validation", "results")
wanted <- commandArgs(trailingOnly = TRUE)

row_of <- function(quantity, value, oracle) {
  data.frame(quantity = quantity, value = as.numeric(value), oracle = as.numeric(oracle))
}
grid_names <- function(prefix, x) sprintf("%s[%d]", prefix, seq_along(x))

# --- data ---------------------------------------------------------------------
kernel_inputs <- function(npar, nobs, nreal, seed) {
  set.seed(seed)
  centre <- function(m) m - rowMeans(m)
  list(par_diff = centre(matrix(rnorm(npar * nreal), npar)),
       obs_diff = centre(matrix(rnorm(nobs * nreal), nobs)),
       obs_resid = matrix(rnorm(nobs * nreal, sd = 0.5), nobs),
       obs_err = matrix(rnorm(nobs * nreal, sd = 0.5), nobs),
       weights = runif(nobs, 0.5, 2), nreal = nreal)
}

# Linear model with a Gaussian prior; the posterior is known in closed form:
# precision C0^-1 + G'G / s^2 (Gelman et al. 2013, ch. 14).
linear_problem <- function(seed, nobs, theta = NULL, npar = 3L, sigma = 0.2, prior_sd = 1.5) {
  set.seed(seed)
  g <- matrix(rnorm(nobs * npar), nobs)
  if (is.null(theta)) theta <- rnorm(npar)
  y <- drop(g %*% theta) + rnorm(nobs, sd = sigma)
  cov_post <- solve(diag(1 / prior_sd^2, npar) + crossprod(g) / sigma^2)
  list(g = g, y = setNames(y, paste0("o", seq_len(nobs))), sigma = sigma, npar = npar,
       prior_sd = prior_sd, cov = cov_post, mean = drop(cov_post %*% crossprod(g, y)) / sigma^2)
}
draw_prior <- function(p, nreal, seed) {
  set.seed(seed)
  matrix(rnorm(nreal * p$npar, sd = p$prior_sd), nreal,
         dimnames = list(NULL, paste0("p", seq_len(p$npar))))
}
smooth_ens <- function(p, prior, obs = p$y, g = p$g, obs_sd = p$sigma, ...) {
  fit <- pesto_ies_callback(function(theta) theta %*% t(g), prior, obs, obs_sd = obs_sd,
                            noptmax = 4L, parcov = rep(p$prior_sd^2, p$npar), verbose = FALSE, ...)
  as.matrix(fit$par_ensemble[, -1L])
}
posterior_mean <- function(seed, nobs, theta = NULL, nreal = 4000L) {
  p <- linear_problem(seed, nobs, theta)
  post <- smooth_ens(p, draw_prior(p, nreal, seed + 1L))
  # In posterior standard deviations, so that one tolerance fits every n; 1 is
  # added because the gate compares relatively.
  row_of(paste0("1 + (mean - exact) / sd, p", seq_len(p$npar)),
         1 + (colMeans(post) - p$mean) / sqrt(diag(p$cov)), 1)
}

# The Kalman gain in dense form, by one solve in observation space.
dense_gain <- function(k, lambda) {
  d <- k$weights * k$obs_diff / sqrt(k$nreal - 1)
  a <- k$par_diff / sqrt(k$nreal - 1)
  a %*% t(d) %*% solve(tcrossprod(d) + (lambda + 1) * diag(nrow(d)))
}
glm_kernel <- function(k, lambda) {
  ensemble_solution(k$par_diff, k$obs_diff, k$obs_resid, par_resid = 0 * k$par_diff, k$weights,
                    parcov_inv = rep(1, nrow(k$par_diff)), Am = matrix(0, 0, 0),
                    cur_lam = lambda, eigthresh = 0)
}
kernel_rows <- function(value, oracle) {
  pick <- round(seq(1, length(oracle), length.out = 25))
  rbind(row_of(sprintf("update[%d]", pick), value[pick], oracle[pick]),
        row_of("1 + largest absolute difference", 1 + max(abs(value - oracle)), 1))
}

# The self-convolution of a cone of radius c in three dimensions, the
# construction behind the Gaspari-Cohn taper (Gaspari & Cohn 1999, sec. 4c).
cone_convolution <- function(z) {
  cone <- function(r) pmax(1 - r, 0)
  at <- function(z) {
    integrate(function(r) vapply(r, function(ri) {
      # mean of the second cone over the sphere of radius ri; u is the squared
      # distance to its centre, and the integrand vanishes from u = 1 on
      if (ri == 0 || z == 0) return(cone(ri) * cone(max(ri, z)) * ri^2 * 2)
      lo <- abs(ri - z)
      hi <- min(ri + z, 1)
      if (lo >= hi) return(0)
      anti <- function(s) s^2 / 2 - s^3 / 3
      cone(ri) * ri^2 * (anti(hi) - anti(lo)) / (ri * z)
    }, numeric(1)), 0, 1, rel.tol = 1e-11, subdivisions = 2000L)$value
  }
  vapply(z, at, numeric(1)) / at(0)
}

# --- scenarios ----------------------------------------------------------------
scenarios <- list(
  "phi-weighted-n200" = function() {
    k <- kernel_inputs(4L, 200L, 10L, 101L)
    row_of(grid_names("phi", 1:10), compute_phi(k$obs_resid, k$weights),
           colSums((k$weights * k$obs_resid)^2))
  },
  "glm-kernel-n30-dense" = function() {
    k <- kernel_inputs(6L, 30L, 80L, 102L)
    kernel_rows(glm_kernel(k, 1.5), -t(dense_gain(k, 1.5) %*% (k$weights * k$obs_resid)))
  },
  "glm-kernel-n2000-dense" = function() {
    k <- kernel_inputs(6L, 2000L, 60L, 103L)
    kernel_rows(glm_kernel(k, 0), -t(dense_gain(k, 0) %*% (k$weights * k$obs_resid)))
  },
  "localised-kernel-n40-dense" = function() {
    k <- kernel_inputs(5L, 40L, 70L, 104L)
    rho <- matrix(runif(5L * 40L), 5L)
    value <- ensemble_solution_localised(k$par_diff, k$obs_diff, k$obs_resid, k$weights, rho,
                                         cur_lam = 1, eigthresh = 0)
    kernel_rows(value, -t((rho * dense_gain(k, 1)) %*% (k$weights * k$obs_resid)))
  },
  "mda-kernel-n25-dense" = function() {
    # More realisations than observations, so nothing is truncated and the
    # update is A D' (D D' + lambda E E')^-1 r exactly.
    k <- kernel_inputs(5L, 25L, 90L, 105L)
    e <- k$obs_err - rowMeans(k$obs_err)
    gain <- tcrossprod(k$par_diff, k$obs_diff) %*%
      solve(tcrossprod(k$obs_diff) + 2 * tcrossprod(e))
    kernel_rows(ensemble_solution_mda(k$par_diff, k$obs_diff, k$obs_resid, k$obs_err,
                                      cur_lam = 2, eigthresh = 0), -t(gain %*% k$obs_resid))
  },
  "zero-weight-is-missing-n60" = function() {
    # An observation of weight zero must act as if it had not been made.
    k <- kernel_inputs(5L, 60L, 70L, 106L)
    k$weights[seq(1, 60, by = 4)] <- 0
    seen <- k$weights > 0
    s <- k
    s$obs_diff <- k$obs_diff[seen, ]
    s$weights <- k$weights[seen]
    kernel_rows(glm_kernel(k, 1), -t(dense_gain(s, 1) %*% (s$weights * k$obs_resid[seen, ])))
  },
  "gaspari-cohn-convolution" = function() {
    z <- c(0.1, 0.35, 0.6, 0.9, 1, 1.2, 1.5, 1.8)
    row_of(paste0("taper at ", z, " radii"), gaspari_cohn(matrix(3 * z, 1L), radius = 3),
           cone_convolution(z))
  },
  "svd-n300-base" = function() {
    set.seed(107L)
    a <- matrix(rnorm(300L * 40L), 300L)
    row_of(grid_names("singular value", 1:40), accelerate_svd(a)$d, svd(a, 0L, 0L)$d)
  },
  "rsvd-known-rank-n400" = function() {
    set.seed(108L)
    d <- c(50, 20, 8, 3, 1)
    u <- qr.Q(qr(matrix(rnorm(400L * 5L), 400L)))
    v <- qr.Q(qr(matrix(rnorm(60L * 5L), 60L)))
    row_of(grid_names("singular value", d), rsvd(u %*% (d * t(v)), k = 5L)$d, d)
  },
  "control-variate-n200-lm" = function() {
    set.seed(109L)
    low <- matrix(rnorm(200L * 3L), 200L)
    sub <- 1:30
    high <- 0.4 + low[sub, ] %*% diag(c(1.2, -0.5, 2)) + rnorm(90L, sd = 0.2)
    value <- mf_control_variate(low, high, low[sub, ])
    oracle <- vapply(1:3, function(j) {
      f <- lm(y ~ x, data.frame(y = high[, j], x = low[sub, j]))
      predict(f, data.frame(x = low[, j]))
    }, numeric(200L))
    pick <- round(seq(1, 600, length.out = 24))
    row_of(sprintf("corrected[%d]", pick), value[pick], oracle[pick])
  },
  "gp-predict-n80-dense" = function() {
    set.seed(110L)
    x <- matrix(runif(80L * 2L), 80L)
    y <- cbind(sin(4 * x[, 1L]) + x[, 2L], x[, 1L] * x[, 2L])
    new <- matrix(runif(10L * 2L), 10L)
    gp <- train_gp_surrogate(x, y, length_scale = 0.4, signal_var = 1.3, noise_var = 1e-3)
    cov_fun <- function(a, b) {
      sq <- outer(rowSums(a^2), rowSums(b^2), "+") - 2 * tcrossprod(a, b)
      1.3 * exp(-0.5 * sq / 0.4^2)
    }
    # Prior mean zero: PESTO does not centre the training outputs.
    oracle <- cov_fun(new, x) %*% solve(cov_fun(x, x) + 1e-3 * diag(80L), y)
    row_of(sprintf("mean[%d]", 1:20), predict_gp_surrogate(gp, new)$mean, oracle)
  },
  "logistic-growth-closed-form" = function() {
    times <- seq(0, 60, by = 5)
    theta <- rbind(c(0.12, 18, 0.4), c(0.2, 9, 1.1))
    colnames(theta) <- c("r", "b_max", "b0")
    value <- pesto_evaluate(crop_growth_forward_model(times, n_steps = 100L), theta)
    oracle <- t(apply(theta, 1L, function(p) {
      p[["b_max"]] / (1 + (p[["b_max"]] / p[["b0"]] - 1) * exp(-p[["r"]] * times[-1L]))
    }))
    row_of(sprintf("biomass[%d]", seq_along(oracle)), value, oracle)
  },
  "seir-desolve" = function() {
    times <- seq(0, 90, by = 10)
    theta <- cbind(beta = c(0.5, 0.9), sigma = c(0.2, 0.3), gamma = c(0.1, 0.25))
    value <- pesto_evaluate(seir_forward_model(times, n_pop = 1000, i0 = 1,
                                               n_steps = 100L), theta)
    oracle <- t(apply(theta, 1L, function(p) {
      rhs <- function(t, s, parms) {
        inf <- p[[1L]] * s[[1L]] * s[[3L]] / 1000
        list(c(-inf, inf - p[[2L]] * s[[2L]], p[[2L]] * s[[2L]] - p[[3L]] * s[[3L]], p[[3L]] * s[[3L]]))
      }
      deSolve::ode(c(999, 0, 1, 0), times, rhs, NULL, rtol = 1e-12, atol = 1e-12)[-1L, 4L]
    }))
    row_of(sprintf("infectious[%d]", seq_along(oracle)), value, oracle)
  },
  "posterior-mean-n24" = function() posterior_mean(201L, 24L),
  "posterior-mean-n200" = function() posterior_mean(202L, 200L),
  "posterior-mean-strong-n2000" = function() posterior_mean(203L, 2000L, theta = c(3, -2, 4)),
  "null-recovery-n200" = function() posterior_mean(204L, 200L, theta = c(0, 0, 0)),
  "posterior-spread-n60" = function() {
    p <- linear_problem(205L, 60L)
    post <- smooth_ens(p, draw_prior(p, 4000L, 206L))
    row_of(paste0("sd ", colnames(post)), apply(post, 2L, sd), sqrt(diag(p$cov)))
  },
  "pestpp-ies-linear-p20-n50" = function() {
    g <- readRDS(file.path("tests", "testthat", "fixtures", "pestpp_ies_tier1_golden.rds"))
    set.seed(g$rng_seed)
    fit <- pesto_ies_callback(function(theta) theta %*% t(g$X), g$prior,
                              setNames(g$obs, sprintf("o%02d", seq_along(g$obs))),
                              obs_sd = g$obs_sd, noptmax = g$noptmax, verbose = FALSE)
    row_of(paste0("10 + mean ", colnames(g$prior)),
           10 + colMeans(as.matrix(fit$par_ensemble[, -1L])), 10 + g$pestpp_posterior_mean)
  },
  "coverage-95-linear" = function() {
    n_sim <- 1000L
    hit <- vapply(seq_len(n_sim), function(i) {
      p <- linear_problem(10000L + i, 20L)
      post <- smooth_ens(p, draw_prior(p, 400L, 20000L + i))
      truth <- p$mean[[1L]] + sqrt(p$cov[1L, 1L]) * rnorm(1L)   # a draw from the exact posterior
      ci <- quantile(post[, 1L], c(0.025, 0.975))
      ci[[1L]] <= truth && truth <= ci[[2L]]
    }, logical(1))
    row_of("coverage of the 95% interval", mean(hit), 0.95)
  },
  "stability-observation-order" = function() {
    k <- kernel_inputs(6L, 50L, 70L, 301L)
    o <- sample(50L)
    m <- k
    m$obs_diff <- k$obs_diff[o, ]
    m$obs_resid <- k$obs_resid[o, ]
    m$weights <- k$weights[o]
    kernel_rows(glm_kernel(m, 1), glm_kernel(k, 1))
  },
  "stability-observation-units" = function() {
    # Observations in other units, with weights in the matching units.
    k <- kernel_inputs(6L, 50L, 70L, 302L)
    unit <- 10^rep(c(-6, 0, 6), length.out = 50L)
    m <- k
    m$obs_diff <- unit * k$obs_diff
    m$obs_resid <- unit * k$obs_resid
    m$weights <- k$weights / unit
    kernel_rows(glm_kernel(m, 1), glm_kernel(k, 1))
  },
  "stability-parameter-units" = function() {
    k <- kernel_inputs(6L, 50L, 70L, 303L)
    unit <- 10^c(-6, -3, 0, 2, 4, 6)
    m <- k
    m$par_diff <- unit * k$par_diff
    value <- glm_kernel(m, 1)
    kernel_rows(sweep(value, 2L, unit, "/"), glm_kernel(k, 1))
  },
  "stability-condition-1e10" = function() {
    # Observation anomalies of condition number 1e10: damping keeps the update
    # finite and equal to the dense solve.
    k <- kernel_inputs(4L, 12L, 40L, 304L)
    s <- svd(k$obs_diff)
    k$obs_diff <- s$u %*% (10^seq(0, -10, length.out = 12L) * t(s$v)) * s$d[[1L]]
    k$weights <- rep(1, 12L)
    kernel_rows(glm_kernel(k, 0), -t(dense_gain(k, 0) %*% k$obs_resid))
  }
)

ids <- if (length(wanted)) wanted else names(scenarios)
stopifnot(all(ids %in% names(scenarios)))
for (id in ids) {
  r <- scenarios[[id]]()
  write.csv(r, file.path(out_dir, paste0(id, ".csv")), row.names = FALSE)
  cat(sprintf("%-32s %3d numbers, largest relative difference %.2e\n", id, nrow(r),
              max(abs(r$value - r$oracle) / abs(r$oracle))))
}
