# The execution grid: every forward-model type by inflation, localisation and
# driver, and a corpus of awkward inputs, each run once with the installed PESTO.
#
#   Rscript tools/execution_grid.R        (from the package root; needs callr, deSolve)
#
# A cell passes when it returns a finite posterior, or refuses with a condition
# class of PESTO's own (an abstention included). `error_untyped` is an error a
# caller can recognise only by its text. Each cell runs in a fresh process with
# a time limit. Writes inst/validation/execution_grid/ledger.csv.

sha <- system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE)
installed <- utils::packageDescription("PESTO")$RemoteSha
if (!is.null(installed) && !startsWith(installed, sha)) {
  message("installed PESTO is ", substr(installed, 1L, 7L), "; the ledger carries that commit")
  sha <- substr(installed, 1L, 7L)
}

run_cell <- function(model, inflation, localisation, driver, edge) {
  suppressPackageStartupMessages(library(PESTO))
  times <- seq(0, 30, by = 5)
  decay <- function(t, y, p) -p[["k"]] * y
  linear <- function(theta) theta %*% rbind(c(1, 0.5, 0.2, 1, 0, 2), c(0, 1, 1, -1, 2, 0.3))
  colnames_of <- function(x) paste0("p", seq_len(x))
  weather <- data.frame(time = 0:30, temp = 18, radn = 15, moisture = 0.7)
  fm <- switch(
    model,
    "function" = linear,
    contract = pesto_forward_model(linear, n_obs = 6L, param_names = c("p1", "p2")),
    ode_rk4 = ode_forward_model(decay, function(p) c(y = p[["y0"]]), times, c("k", "y0")),
    ode_desolve = ode_forward_model(decay, function(p) c(y = p[["y0"]]), times, c("k", "y0"),
                                    solver = "desolve"),
    crop_growth = crop_growth_forward_model(times),
    seir = seir_forward_model(times),
    crop_lai_biomass = crop_lai_biomass_forward_model(times, weather),
    multifidelity = pesto_multifidelity_model(list(
      pesto_forward_model(linear, n_obs = 6L, fidelity = 0L),
      pesto_forward_model(function(x) linear(x) + 0.1, n_obs = 6L, fidelity = 1L)), costs = c(1, 9)))
  centre <- switch(model, "function" = , contract = , multifidelity = c(p1 = 1, p2 = -0.5),
                   ode_rk4 = , ode_desolve = c(k = 0.1, y0 = 10),
                   crop_growth = c(r = 0.15, b_max = 15, b0 = 0.5),
                   seir = c(beta = 0.6, sigma = 0.25, gamma = 0.15),
                   crop_lai_biomass = c(c1 = 0.25, c2 = 0.05, c3 = 0.08, c4 = 1.5, c5 = 0.01,
                                        l0 = 0.05, w0 = 5))
  if (S7::S7_inherits(fm, pesto_forward_model) && length(fm@param_names)) names(centre) <- fm@param_names
  set.seed(1)
  draws <- function(n) {
    z <- matrix(stats::rnorm(n * length(centre)), n)
    m <- if (model %in% c("function", "contract", "multifidelity")) {
      sweep(z, 2L, centre, "+")
    } else {
      sweep(exp(0.1 * z), 2L, centre, "*")
    }
    colnames(m) <- names(centre)
    m
  }
  prior <- draws(40L)
  truth <- matrix(centre, 1L, dimnames = list(NULL, names(centre)))
  y <- as.numeric(if (is.function(fm)) fm(truth) else pesto_evaluate(fm, truth))
  obs_sd <- 0.05 * max(abs(y))
  obs <- stats::setNames(y + stats::rnorm(length(y), sd = obs_sd), paste0("o", seq_along(y)))
  switch(
    edge,
    none = NULL,
    na_in_obs = obs[2L] <- NA,
    all_na_obs = obs[] <- NA_real_,
    inf_in_obs = obs[2L] <- Inf,
    empty_obs = obs <- numeric(0),
    na_in_prior = prior[3L, 1L] <- NA,
    inf_in_prior = prior[3L, 1L] <- Inf,
    constant_parameter = prior[, 1L] <- 1,
    one_realisation = prior <- prior[1L, , drop = FALSE],
    more_parameters_than_members = prior <- prior[1:2, , drop = FALSE],
    zero_obs_sd = obs_sd <- 0,
    negative_obs_sd = obs_sd <- -1,
    character_prior = prior <- matrix(letters[1:8], 4L, dimnames = list(NULL, names(centre))),
    data_frame_prior = prior <- as.data.frame(prior),
    wrong_output_length = fm <- function(theta) matrix(0, nrow(theta), 3L),
    model_always_fails = fm <- function(theta) stop("engine down"),
    model_returns_na = fm <- function(theta) matrix(NA_real_, nrow(theta), 6L),
    constant_model = fm <- function(theta) matrix(1, nrow(theta), 6L)
  )
  infl <- pesto_inflation(inflation, factor = if (inflation == "multiplicative") 1.1 else 1)
  loc <- switch(localisation, none = pesto_localisation("none"),
                correlation = pesto_localisation("correlation", taper = "soft"),
                distance = pesto_localisation(
                  "distance", radius = 2, distances = matrix(0.5, length(centre), length(obs))))
  args <- list(fm, prior, obs, obs_sd = obs_sd, inflation = infl, localisation = loc, verbose = FALSE)
  fit <- suppressWarnings(if (driver == "callback") {
    do.call(pesto_ies_callback, c(args, noptmax = 2L))
  } else {
    n <- length(obs)
    do.call(pesto_ies_filter, c(args, list(windows = list(seq_len(n %/% 2L), (n %/% 2L + 1L):n))))
  })
  if (is_pesto_abstention(fit)) return(c("refuse_typed", paste("abstention:", fit$reason)))
  post <- as.matrix(fit$par_ensemble[, -1L])
  if (all(is.finite(post))) c("fit", "") else c("silent_nonfinite", "posterior holds NA or Inf")
}

one <- function(i) {
  g <- grid[i, ]
  got <- tryCatch(
    callr::r(function(f, a) {
      tryCatch(do.call(f, a), error = function(e) {
        own <- setdiff(class(e), c("simpleError", "error", "condition", "Rcpp::exception", "C++Error",
                                   "rlang_error"))
        c(if (length(own)) "refuse_typed" else "error_untyped", paste(conditionMessage(e), collapse = " "))
      })
    }, list(run_cell, as.list(g[1:5])), timeout = 60),
    callr_timeout_error = function(e) c("timeout", ""),
    error = function(e) c("crash", conditionMessage(e)))
  data.frame(cell = paste(unlist(g[1:5]), collapse = "/"), expected = g$expected,
             observed = if (got[[1L]] == "fit") "fits" else if (got[[1L]] == "refuse_typed") "refuses" else got[[1L]],
             class = got[[1L]], sha = sha, date = format(Sys.Date()),
             message = substr(gsub("[\r\n,]+", " ", got[[2L]]), 1L, 140L))
}

models <- c("function", "contract", "ode_rk4", "ode_desolve", "crop_growth", "seir",
            "crop_lai_biomass", "multifidelity")
grid <- rbind(
  expand.grid(model = models, inflation = c("none", "rtps", "adaptive", "multiplicative"),
              localisation = c("none", "correlation", "distance"), driver = c("callback", "filter"),
              edge = "none", expected = "fits", stringsAsFactors = FALSE),
  expand.grid(model = "function", inflation = "none", localisation = "none",
              driver = c("callback", "filter"),
              edge = c("constant_parameter", "more_parameters_than_members", "data_frame_prior",
                       "constant_model"),
              expected = "fits", stringsAsFactors = FALSE),
  expand.grid(model = "function", inflation = "none", localisation = "none",
              driver = c("callback", "filter"),
              edge = c("na_in_obs", "all_na_obs", "inf_in_obs", "empty_obs", "na_in_prior", "inf_in_prior",
                       "one_realisation", "zero_obs_sd", "negative_obs_sd", "character_prior",
                       "wrong_output_length", "model_always_fails", "model_returns_na"),
              expected = "refuses", stringsAsFactors = FALSE))
ledger <- do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), one, mc.cores = 3L))
write.csv(ledger, file.path("inst", "validation", "execution_grid", "ledger.csv"), row.names = FALSE)
print(table(expected = ledger$expected, class = ledger$class))
print(ledger[ledger$observed != ledger$expected | ledger$class == "error_untyped", c("cell", "class", "message")],
      row.names = FALSE, right = FALSE)
