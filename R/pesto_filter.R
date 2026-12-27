# pesto_filter.R -- Sequential (filter-mode) Iterative Ensemble Smoother.
#
# Where pesto_ies_callback() is a *smoother* (assimilate all observations
# in one batch), pesto_ies_filter() is a *filter*: it assimilates
# time-ordered observation windows one after another, the posterior of
# each window becoming the prior of the next. Calibration parameters are
# static; what evolves is the information assimilated. The use case is
# in-season assimilation -- stream a growing season's observations
# (satellite, soil-moisture) into a running ensemble and read off a
# tightening parameter posterior after each window, rather than only at
# season end.
#
# It reuses the §1 forward-model contract (so it is parallel- and
# multi-fidelity-ready through pesto_evaluate()) and the C++
# ensemble_solution() GLM kernel (Chen & Oliver 2013).

#' Run a Sequential (Filter-Mode) Iterative Ensemble Smoother
#'
#' Assimilates observations in time-ordered **windows** against a static
#' parameter ensemble. Each window runs an IES Gauss-Levenberg-Marquardt
#' update using only that window's observation block; the updated ensemble
#' is carried forward as the prior for the next window. This is the
#' filtering analogue of [pesto_ies_callback()]: instead of one batch
#' assimilation of all observations, the posterior is refined window by
#' window and is available after each.
#'
#' @section Filter vs smoother:
#' [pesto_ies_callback()] forms parameter residuals against the *original*
#' prior mean and assimilates every observation together. Here each window
#' forms residuals against the *current* (carried-forward) ensemble mean
#' and assimilates only its own block, so information accrues sequentially.
#' The carried-forward ensemble itself encodes the background covariance, so
#' the sequential behaviour comes from propagating the ensemble, not from an
#' explicit prior term.
#'
#' @section Ensemble size:
#' The spread is reliable only when the ensemble is large for the number of
#' parameters. Below 10 realisations per parameter the call gives a warning of
#' class `pesto_small_ensemble_warning`; see [pesto_ies_callback()].
#'
#' @section Multi-fidelity:
#' When `forward_model` is a [pesto_multifidelity_model()], `fidelity_schedule`
#' selects the fidelity level evaluated at each *window* (recycled / padded
#' to the number of windows; default: highest fidelity throughout). Mixing
#' levels is experimental: the bias of a cheap level stays in the posterior, and
#' a schedule that uses one gives a warning of class
#' `pesto_low_fidelity_warning`.
#'
#' @section Observation names:
#' When `obs` and the columns of the model output carry the same names, they
#' are matched by name, whatever their order. When both are named and the names
#' differ, they are matched by position, with a warning of class
#' `pesto_obs_names_warning`. A named `obs_sd` follows the same rule.
#'
#' @section Refused inputs:
#' A `prior_ensemble` with fewer than two realisations or with values that are
#' not finite, an `obs` with missing or infinite values, an `obs_sd` that is not
#' positive or has the wrong length, and invalid `windows` stop the call with an error of class `pesto_input_error`,
#' which [tryCatch()] can handle by name.
#'
#' @param forward_model A function `function(theta) -> obs`, a
#'   [pesto_forward_model()], or a [pesto_multifidelity_model()] (then see
#'   `fidelity_schedule`). The model maps the full `nreal x npar` parameter
#'   matrix to the full `nreal x nobs` observation matrix; windows select
#'   columns of that output. A bare function is auto-wrapped via
#'   [as_forward_model()]. See [pesto_ies_callback()] for the contract.
#' @param prior_ensemble Matrix or data.table, `nreal x npar`.
#' @param obs Named numeric vector of length `nobs`. The full set of
#'   target observations; `windows` indexes into it. Missing or infinite
#'   values are refused.
#' @param obs_sd Numeric scalar or length-`nobs` vector. Observation
#'   standard deviation(s); weights are `1 / obs_sd`.
#' @param windows A list of integer vectors. Each element gives the
#'   observation indices (into `obs`, `1`-based) assimilated at that
#'   window, in assimilation order. Windows must be **disjoint** (no
#'   observation assimilated twice) and need not cover all of `obs`.
#' @param window_noptmax Integer scalar or vector. IES iterations *within*
#'   each window (default `1L`, the pure filter; `> 1` gives an iterated
#'   filter per window). A scalar is recycled; a short vector is
#'   right-padded with its last value.
#' @param lambda Numeric scalar or per-window vector. Marquardt lambda
#'   (default `1.0`; recycled / right-padded across windows). Only available
#'   under `obs_perturbation = "none"`: under the default `"mda"` the
#'   damping is the ES-MDA inflation of the inner iterations
#'   (`alpha = lambda + 1`) and is set through `mda_alpha`, so supplying
#'   `lambda` there is an error rather than a silently ignored argument.
#' @param obs_perturbation Character, `"mda"` (default) or `"none"`. Whether
#'   each realisation assimilates its own perturbed observation block. See
#'   *Posterior spread and observation perturbation* in
#'   [pesto_ies_callback()]; the scheme is identical, applied window by
#'   window.
#' @param mda_alpha Numeric vector or `NULL`. The ES-MDA inflation schedule
#'   used *within* each window, one entry per inner iteration (recycled /
#'   right-padded to `window_noptmax`). `NULL` (default) uses the uniform
#'   schedule \eqn{\alpha_j = }`window_noptmax`. Windows are disjoint, so
#'   each observation block is assimilated exactly once and the
#'   \eqn{\sum_j 1/\alpha_j = 1} budget is spent inside a window, not
#'   across windows.
#' @param seed Integer or `NULL`. As in [pesto_ies_callback()]: when
#'   supplied, `set.seed(seed)` runs once before the filter and the value is
#'   recorded on the result for [as_manifest()] to carry.
#' @param fidelity_schedule Integer vector or `NULL`. Per-window fidelity
#'   level for a [pesto_multifidelity_model()] (see *Multi-fidelity*).
#' @param parcov Deprecated: it changes nothing and gives a warning. The prior
#'   spread is that of `prior_ensemble`.
#' @param eigthresh Numeric. Singular values below this fraction of the largest
#'   are dropped (default `1e-6`). Must be less than 1.
#' @param use_approx Deprecated: `FALSE` changes nothing and gives a warning.
#' @param inflation A [pesto_inflation()] specification, or `NULL` (default),
#'   applied within each window's inner update. Read *When to use it* in
#'   [pesto_inflation()] first.
#' @param localisation A [pesto_localisation()] specification, or `NULL`
#'   (default), applied to the gain of each window. See
#'   [pesto_localisation()] for when it helps. For
#'   `method = "distance"`, give the distances (or `obs_coords`) for all of
#'   `obs`; each window uses the columns of its own observations.
#' @param on_failure Character. `"na"` (default) leaves failed realisations
#'   out of the ensemble, lists them in `missed_update` and warns; `"stop"` aborts
#'   on any failure. A run fails when any of its outputs is missing or
#'   infinite.
#' @param verbose Logical. Print a per-window phi summary.
#'
#' @return A list of class
#'   `c("pesto_ies_filter_result", "pesto_ies_result")` with components:
#'   \describe{
#'     \item{phi}{data.table of per-realisation phi by window (on that
#'       window's observation block).}
#'     \item{par_ensemble}{Final parameter ensemble (data.table), without the
#'       realisations in `missed_update`.}
#'     \item{obs_ensemble}{Model output of `par_ensemble`, full `nobs` columns
#'       (data.table).}
#'     \item{windows}{List of per-window metadata: assimilated indices,
#'       lambda, the window's ES-MDA inflation schedule `mda_alpha`,
#'       mean phi, per-parameter ensemble mean and standard
#'       deviation (the sd trace shows the posterior tightening), and
#'       failure count.}
#'     \item{runtime_seconds, n_forward_evals, failure_rate}{Run totals.}
#'     \item{n_failures}{Total number of realisation-level evaluations that
#'       failed, as in [pesto_ies_callback()].}
#'     \item{missed_update}{Rows of `prior_ensemble` that left the ensemble
#'       because their model run failed, as in [pesto_ies_callback()].}
#'     \item{fidelity}{Multi-fidelity provenance (or `NULL`), as in
#'       [pesto_ies_callback()].}
#'     \item{obs_perturbation}{Assimilation-scheme provenance: `scheme`, the
#'       per-window ES-MDA inflation schedules `alpha`, the run `seed`, and
#'       `obs_noise` -- the noise ensemble of the final inner update, whose
#'       rows are the *last window's* observation block.}
#'   }
#' @references
#' Chen, Y. & Oliver, D.S. (2013). Levenberg-Marquardt forms of the
#' iterative ensemble smoother for efficient history matching and
#' uncertainty quantification. *Computational Geosciences*, 17(4),
#' 689--703.
#'
#' Emerick, A.A. & Reynolds, A.C. (2013). Ensemble smoother with multiple
#' data assimilation. *Computers & Geosciences*, 55, 3--15.
#' @seealso [pesto_ies_callback()] for the batch smoother;
#'   [pesto_multifidelity_model()] for fidelity stacks; [as_manifest()]
#'   to wrap the result in the ensemble-manifest contract.
#' @export
#' @examples
#' # Linear-Gaussian recovery, assimilated in three observation windows.
#' set.seed(1)
#' npar <- 3; nobs <- 9; nreal <- 80
#' G <- matrix(rnorm(nobs * npar), nobs, npar)
#' theta_true <- c(1.0, -0.5, 2.0)
#' y <- as.numeric(G %*% theta_true) + rnorm(nobs, sd = 0.05)
#' f <- function(theta) theta %*% t(G)
#' prior <- matrix(rnorm(nreal * npar), nreal, npar,
#'                 dimnames = list(NULL, paste0("p", 1:npar)))
#' fit <- pesto_ies_filter(
#'   forward_model  = f, prior_ensemble = prior,
#'   obs = setNames(y, paste0("o", 1:nobs)), obs_sd = 0.05,
#'   windows = list(1:3, 4:6, 7:9), verbose = FALSE
#' )
#' # Posterior sd should shrink window over window:
#' vapply(fit$windows, function(w) mean(w$par_sd), numeric(1))
pesto_ies_filter <- function(forward_model,
                             prior_ensemble,
                             obs,
                             obs_sd,
                             windows,
                             window_noptmax = 1L,
                             lambda = 1.0,
                             fidelity_schedule = NULL,
                             parcov = NULL,
                             eigthresh = 1e-6,
                             use_approx = TRUE,
                             inflation = NULL,
                             localisation = NULL,
                             on_failure = c("na", "stop"),
                             verbose = TRUE,
                             obs_perturbation = c("mda", "none"),
                             mda_alpha = NULL,
                             seed = NULL) {

  # Validate inputs -----------------------------------------------------
  lambda_supplied <- !missing(lambda)
  on_failure <- match.arg(on_failure)
  obs_perturbation <- .check_obs_perturbation(obs_perturbation)
  if (obs_perturbation == "none" && !is.null(mda_alpha)) {
    stop(
      paste0("`mda_alpha` is only meaningful when ",
             "`obs_perturbation = \"mda\"`."),
      call. = FALSE
    )
  }
  if (obs_perturbation == "mda" && lambda_supplied) {
    stop(
      paste0(
        "`lambda` is per-window, but under `obs_perturbation = \"mda\"` the ",
        "Marquardt damping is the ES-MDA inflation of the *inner* ",
        "iterations (alpha = lambda + 1) and is derived from `mda_alpha`. ",
        "Set the schedule with `mda_alpha`, or pass ",
        "`obs_perturbation = \"none\"` to control `lambda` directly."
      ),
      call. = FALSE
    )
  }
  .check_pesto_ies_callback_inputs(forward_model, 1L, eigthresh)
  .check_inflation(inflation)
  .check_localisation(localisation)
  .check_lambda(lambda)
  .warn_inert_arguments(parcov, use_approx)

  # Coerce prior ensemble -----------------------------------------------
  if (data.table::is.data.table(prior_ensemble) ||
      is.data.frame(prior_ensemble)) {
    par_names_local <- setdiff(names(prior_ensemble), "real_name")
    par_mat <- as.matrix(
      data.table::as.data.table(prior_ensemble)[, par_names_local,
                                                with = FALSE]
    )
  } else {
    par_mat <- as.matrix(prior_ensemble)
    par_names_local <- colnames(par_mat)
    if (is.null(par_names_local)) {
      par_names_local <- paste0("par", seq_len(ncol(par_mat)))
      colnames(par_mat) <- par_names_local
    }
  }
  storage.mode(par_mat) <- "double"
  nreal <- nrow(par_mat)
  npar  <- ncol(par_mat)
  if (nreal < 2L) {
    .stop_input("`prior_ensemble` must contain at least 2 realisations.")
  }
  .check_prior_finite(par_mat)
  if (obs_perturbation == "mda") .warn_small_ensemble(par_mat)
  # NOTE: see the identical NOTE in R/pesto_run.R -- an `nreal <= npar`
  # "over-determination guard" was considered and dropped as unsound (it
  # would conflict with PESTO's own SVD-truncation-supported
  # highly-parameterised-problem capability).

  # Coerce observations + weights ---------------------------------------
  obs_vec <- as.numeric(obs)
  obs_names_local <- names(obs)
  if (is.null(obs_names_local)) {
    obs_names_local <- paste0("obs", seq_along(obs_vec))
  }
  nobs <- length(obs_vec)
  .check_obs_finite(obs_vec, obs_names_local)

  obs_sd_vec <- as.numeric(.align_obs_sd(obs_sd, names(obs)))
  if (length(obs_sd_vec) == 1L) obs_sd_vec <- rep(obs_sd_vec, nobs)
  if (length(obs_sd_vec) != nobs || anyNA(obs_sd_vec) ||
        any(obs_sd_vec <= 0)) {
    .stop_input("`obs_sd` must be a positive scalar or length-nobs vector.")
  }
  weights <- 1.0 / obs_sd_vec

  # Validate windows ----------------------------------------------------
  .check_windows(windows, nobs)
  nwindows <- length(windows)

  # Prior covariance diagonal -------------------------------------------
  if (is.null(parcov)) {
    parcov_diag <- apply(par_mat, 2L, stats::var)
    parcov_diag[parcov_diag <= 0 | !is.finite(parcov_diag)] <- 1.0
  } else {
    parcov_diag <- as.numeric(parcov)
    if (length(parcov_diag) != npar || any(parcov_diag <= 0)) {
      stop(sprintf("`parcov` must be a positive length-%d vector.", npar),
        call. = FALSE
      )
    }
  }
  parcov_inv <- 1.0 / parcov_diag

  # Per-window lambda + inner-iteration schedules -----------------------
  lambda_seq    <- .recycle_to(as.numeric(lambda), nwindows)
  if (!.is_count(window_noptmax)) {
    stop("`window_noptmax` entries must be positive integers (>= 1).",
      call. = FALSE
    )
  }
  inner_seq     <- .recycle_to(as.integer(window_noptmax), nwindows)

  # ES-MDA inflation schedule, one per window. Windows are disjoint, so each
  # observation block is assimilated exactly once and the sum(1 / alpha) == 1
  # budget is spent *within* a window across its `window_noptmax` inner
  # iterations -- not across windows.
  alpha_by_window <- if (obs_perturbation == "mda") {
    lapply(inner_seq, function(m) {
      .mda_alpha_schedule(mda_alpha, lambda, FALSE, m)$alpha
    })
  } else {
    lapply(inner_seq, function(m) rep(NA_real_, m))
  }
  if (obs_perturbation == "mda") {
    lambda_seq <- vapply(alpha_by_window, function(a) a[1L] - 1.0, numeric(1L))
  }

  # Observation-noise stream (see `pesto_ies_callback()` for the contract).
  noise_seed <- NA_integer_
  if (!is.null(seed)) {
    noise_seed <- .check_seed(seed)
    set.seed(noise_seed)
  }
  obs_noise_last <- NULL

  # Forward-model evaluation contract (mirrors pesto_ies_callback) ------
  is_mf <- S7::S7_inherits(forward_model, pesto_multifidelity_model)
  if (is_mf) {
    n_levels   <- length(forward_model@levels)
    fid_sched  <- .resolve_fidelity_schedule(fidelity_schedule,
                                             n_levels, nwindows)
    top_level  <- n_levels - 1L
    .warn_low_fidelity(fid_sched, top_level)
    eval_model <- forward_model
  } else {
    fid_sched  <- NULL
    top_level  <- 0L
    eval_model <- .fm_with_nobs(
      as_forward_model(forward_model, on_failure = on_failure), nobs
    )
  }
  lvl_for <- function(k) if (is_mf) fid_sched[k] else 0L
  align <- .obs_aligner(names(obs))
  eval_at <- function(pm, level) {
    align(
      if (is_mf) {
        pesto_evaluate(eval_model, pm, level = level)
      } else {
        pesto_evaluate(eval_model, pm)
      }
    )
  }

  # Sequential window loop ----------------------------------------------
  phi_history    <- vector("list", nwindows)
  win_meta       <- vector("list", nwindows)
  total_evals    <- 0L
  total_failures <- 0L
  # Prior row numbers of the realisations still in the ensemble.
  kept           <- seq_len(nreal)

  t0 <- proc.time()["elapsed"]

  obs_mat <- eval_at(par_mat, lvl_for(1L))
  total_evals    <- total_evals + nrow(par_mat)
  total_failures <- total_failures + attr(obs_mat, "n_failures")

  for (k in seq_len(nwindows)) {
    idx          <- as.integer(windows[[k]])
    obs_blk_vec  <- obs_vec[idx]
    weights_blk  <- weights[idx]
    # Filter prior: residuals are taken against the ensemble carried in
    # to this window (recomputed once, held across its inner iterations).
    prior_mean_k <- colMeans(par_mat)
    loc_k        <- .localisation_window(localisation, idx, nobs)

    last_phi  <- NULL
    n_start   <- length(kept)
    last_diag <- NULL
    for (j in seq_len(inner_seq[k])) {
      alpha_kj <- alpha_by_window[[k]][j]
      if (obs_perturbation == "mda") {
        runs <- kept[.finite_rows(obs_mat[, idx, drop = FALSE])]
        obs_noise_last <- .draw_obs_noise(length(idx), length(runs),
                                          obs_sd_vec[idx], scale = alpha_kj)
        dimnames(obs_noise_last) <- list(obs_names_local[idx],
                                         sprintf("real_%d", runs))
        lambda_kj <- alpha_kj - 1.0
      } else {
        lambda_kj <- lambda_seq[k]
      }
      blk <- .ies_glm_block(
        par_mat       = par_mat,
        obs_block     = obs_mat[, idx, drop = FALSE],
        obs_vec_block = obs_blk_vec,
        weights_block = weights_blk,
        parcov_inv    = parcov_inv,
        prior_mean    = prior_mean_k,
        lambda        = lambda_kj,
        eigthresh     = eigthresh,
        use_approx    = use_approx,
        window        = k,
        inflation     = inflation,
        localisation  = loc_k,
        obs_noise     = obs_noise_last,
        failure_note  = .failure_note(obs_mat)
      )
      if (is_pesto_abstention(blk)) return(blk)
      par_mat   <- blk$par_mat
      last_phi  <- blk$phi
      kept      <- kept[blk$ok]
      last_diag <- blk$diag
      if (j < inner_seq[k]) {
        obs_mat <- eval_at(par_mat, lvl_for(k))
        total_evals    <- total_evals + nrow(par_mat)
        total_failures <- total_failures + attr(obs_mat, "n_failures")
      }
    }

    phi_history[[k]] <- data.table::data.table(
      window      = k,
      realisation = kept,
      phi         = last_phi
    )
    par_mean_k <- colMeans(par_mat)
    par_sd_k   <- apply(par_mat, 2L, stats::sd)
    win_meta[[k]] <- c(
      list(
        window      = k,
        obs_indices = idx,
        lambda      = lambda_seq[k],
        mda_alpha   = alpha_by_window[[k]],
        mean_phi    = mean(last_phi),
        par_mean    = stats::setNames(par_mean_k, par_names_local),
        par_sd      = stats::setNames(par_sd_k, par_names_local),
        n_failures  = n_start - length(kept)
      ),
      if (is.null(last_diag)) list() else last_diag
    )
    if (verbose) {
      message(sprintf(
        paste0("[pesto_ies_filter] window %d/%d: %d obs, phi mean=%.4g, ",
               "mean par sd=%.4g (lambda=%.3g)"),
        k, nwindows, length(idx), mean(last_phi), mean(par_sd_k),
        lambda_seq[k]
      ))
    }

    # Carry the updated ensemble forward to the next window.
    if (k < nwindows) {
      obs_mat <- eval_at(par_mat, lvl_for(k + 1L))
      total_evals    <- total_evals + nrow(par_mat)
      total_failures <- total_failures + attr(obs_mat, "n_failures")
    }
  }

  # Final refresh at the highest fidelity -------------------------------
  obs_mat_final <- eval_at(par_mat, top_level)
  total_evals    <- total_evals + nrow(par_mat)
  total_failures <- total_failures + attr(obs_mat_final, "n_failures")

  runtime <- as.numeric(proc.time()["elapsed"] - t0)

  # Assemble result -----------------------------------------------------
  par_dt <- data.table::as.data.table(par_mat)
  data.table::setnames(par_dt, par_names_local)
  par_dt[, real_name := paste0("real_", kept)]
  data.table::setcolorder(par_dt, c("real_name", par_names_local))

  obs_dt <- data.table::as.data.table(obs_mat_final)
  data.table::setnames(obs_dt, obs_names_local)
  obs_dt[, real_name := paste0("real_", kept)]
  data.table::setcolorder(obs_dt, c("real_name", obs_names_local))

  fidelity_record <- if (is_mf) {
    list(
      type        = "multifidelity",
      schedule    = as.integer(fid_sched),
      final_level = as.integer(top_level),
      n_levels    = as.integer(n_levels),
      costs       = as.numeric(eval_model@costs)
    )
  } else {
    NULL
  }

  output <- list(
    phi             = data.table::rbindlist(phi_history),
    par_ensemble    = par_dt,
    obs_ensemble    = obs_dt,
    windows         = win_meta,
    runtime_seconds = runtime,
    n_forward_evals = total_evals,
    failure_rate    = total_failures / total_evals,
    n_failures      = as.integer(total_failures),
    missed_update   = .missed_update(kept, nreal),
    fidelity        = fidelity_record,
    # Assimilation inputs preserved for as_manifest(). `iterations` is the
    # manifest-facing per-step record; for the filter, one entry per window,
    # carrying the dispersion / countermeasure diagnostics when present.
    iterations      = lapply(win_meta, function(w) {
      w[intersect(
        c("lambda", "spread_ess", "spread_ess_ratio", "inflation_method",
          "inflation_factor", "retention", "localisation", "loc_threshold",
          "loc_frac_active"),
        names(w)
      )]
    }),
    obs_target      = stats::setNames(obs_vec, obs_names_local),
    obs_sd          = stats::setNames(obs_sd_vec, obs_names_local),
    weights         = stats::setNames(weights, obs_names_local),
    obs_perturbation = list(
      scheme    = obs_perturbation,
      alpha     = alpha_by_window,
      seed      = noise_seed,
      obs_noise = obs_noise_last
    )
  )
  class(output) <- c("pesto_ies_filter_result", "pesto_ies_result")
  output
}


# Single-window IES GLM update on an observation block. Delegates the update
# math (anomalies, localised / standard solve, inflation, spread-ESS) to the
# shared `.ies_apply_update()` core, restricted to this window's column subset
# and against a window-local prior mean. Returns the updated ensemble without the
# realisations that failed, block phi, the rows kept, and the step diagnostics.
# `obs_noise` has a column for each realisation that ran.
.ies_glm_block <- function(par_mat, obs_block, obs_vec_block,
                           weights_block, parcov_inv, prior_mean,
                           lambda, eigthresh, use_approx, window,
                           inflation = NULL, localisation = NULL,
                           obs_noise = NULL, failure_note = "") {
  ok <- .finite_rows(obs_block)
  if (sum(ok) < 2L) {
    # Reliability gate: degenerate ensemble (mirrors pesto_ies_callback();
    # see R/pesto_run.R). Returns a typed abstention rather than stopping;
    # the caller (pesto_ies_filter()) recognises it via is_pesto_abstention()
    # and returns it immediately.
    return(pesto_abstention(
      "degenerate_ensemble",
      detail = sprintf(
        "window %d: %d of %d realisations succeeded (fewer than 2).%s",
        window, sum(ok), nrow(obs_block), failure_note
      ),
      diagnostics = list(window = window, n_ok = sum(ok),
                        nreal = nrow(obs_block))
    ))
  }
  par_ok <- par_mat[ok, , drop = FALSE]
  obs_ok <- obs_block[ok, , drop = FALSE]

  step <- .ies_apply_update(
    par_ok       = par_ok,
    obs_ok       = obs_ok,
    obs_vec      = obs_vec_block,
    weights      = weights_block,
    parcov_inv   = parcov_inv,
    prior_mean   = prior_mean,
    lambda       = lambda,
    eigthresh    = eigthresh,
    use_approx   = use_approx,
    iter         = window,
    inflation    = inflation,
    localisation = localisation,
    obs_noise    = obs_noise
  )
  par_ok[] <- step$par_ok_new
  list(par_mat = par_ok, phi = step$phi, ok = which(ok), diag = step$diag)
}


# Recycle / right-pad a vector to length n (last value repeated).
.recycle_to <- function(x, n) {
  if (length(x) >= n) return(x[seq_len(n)])
  c(x, rep(x[length(x)], n - length(x)))
}


# Validate the `windows` list: non-empty list of disjoint, in-range,
# 1-based integer index vectors.
.check_windows <- function(windows, nobs) {
  if (!is.list(windows) || length(windows) == 0L) {
    .stop_input("`windows` must be a non-empty list of integer index vectors.")
  }
  seen <- integer(0)
  for (k in seq_along(windows)) {
    wi <- suppressWarnings(as.integer(windows[[k]]))
    if (length(wi) == 0L || anyNA(wi) || any(wi < 1L) || any(wi > nobs)) {
      .stop_input(
        sprintf(
          "`windows[[%d]]` must be a non-empty vector of integers in [1, %d].",
          k, nobs
        )
      )
    }
    if (anyDuplicated(wi)) {
      .stop_input(sprintf("`windows[[%d]]` has duplicate indices.", k))
    }
    if (length(intersect(wi, seen)) > 0L) {
      .stop_input(
        sprintf(
          "`windows[[%d]]` overlaps an earlier window; windows must be disjoint.",
          k
        )
      )
    }
    seen <- c(seen, wi)
  }
  invisible(TRUE)
}
