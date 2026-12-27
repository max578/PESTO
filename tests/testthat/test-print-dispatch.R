# Run as a user would, from a fresh session: inside the package namespace the
# print methods are found even when a user's call does not find them.

test_that("print() at the console reaches the package's methods", {
  skip_on_cran()
  script <- tempfile(fileext = ".R")
  on.exit(unlink(script))
  writeLines(c(
    sprintf(".libPaths(%s)", paste(deparse(.libPaths()), collapse = "")),
    "suppressPackageStartupMessages(library(PESTO))",
    "set.seed(1)",
    "g <- matrix(rnorm(12), 4, 3)",
    "prior <- matrix(rnorm(120), 40, 3)",
    "fit <- pesto_ies_callback(function(t) t %*% t(g), prior,",
    "  drop(g %*% c(1, 0, 1)), obs_sd = 0.1, verbose = FALSE)",
    "print(fit)",
    "print(pesto_inflation('rtps'))",
    "print(pesto_localisation('correlation'))",
    "print(pesto_abstention('x'))",
    "print(as_manifest(fit))"
  ), script)
  out <- system2(file.path(R.home("bin"), "Rscript"),
                 c("--vanilla", shQuote(script)), stdout = TRUE,
                 stderr = FALSE)

  expect_lt(length(out), 60L)
  for (banner in c("<pesto_ies_result>", "<pesto_inflation>",
                   "<pesto_localisation>", "<pesto_abstention>",
                   "pesto_ensemble_manifest")) {
    expect_true(any(startsWith(out, banner) | grepl(banner, out, fixed = TRUE)),
                info = banner)
  }
})
