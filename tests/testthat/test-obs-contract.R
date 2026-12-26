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
