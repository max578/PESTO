# internal_validation.R -- Shared argument validators.
#
# Internal helpers used by exported functions to delegate validation
# out of function bodies. Each helper signals failure via
# `stop(call. = FALSE, ...)` with a backticked argument name so the
# caller sees the offending argument exactly as it was named at the
# call site. None of these are exported; they are loaded into every
# function body via `.assert_*()` and `.check_*()` calls.

#' Stop on a refused input, with an error class of its own
#'
#' Raises an error of class `pesto_input_error` that carries no call.
#'
#' @param msg Character. The complete error message.
#'
#' @noRd
#' @keywords internal
.stop_input <- function(msg) {
  stop(structure(
    class = c("pesto_input_error", "error", "condition"),
    list(message = msg, call = NULL)
  ))
}

#' Give a warning with a class of its own
#'
#' @param class Character. The warning class.
#' @param msg Character. The complete warning message.
#'
#' @noRd
#' @keywords internal
.warn_class <- function(class, msg) {
  warning(structure(
    class = c(class, "warning", "condition"),
    list(message = msg, call = NULL)
  ))
}

#' Assert that a value is a single finite positive number
#'
#' @param x Value to check.
#' @param name Character. Argument name used in the error message.
#'
#' @return Invisibly returns `TRUE` when the check passes.
#'
#' @noRd
#' @keywords internal
.assert_positive_scalar <- function(x, name) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x <= 0) {
    stop(sprintf("`%s` must be a single positive number.", name),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Assert that a value is a single non-negative finite number
#'
#' @noRd
#' @keywords internal
.assert_nonneg_scalar <- function(x, name) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x < 0) {
    stop(sprintf("`%s` must be a single non-negative number.", name),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Assert that a value is a single non-empty character string
#'
#' @noRd
#' @keywords internal
.assert_character_scalar <- function(x, name) {
  if (length(x) != 1L || !is.character(x) || is.na(x) || !nzchar(x)) {
    stop(
      sprintf("`%s` must be a single non-empty character string.", name),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Assert that a value is a single logical (TRUE / FALSE; not NA)
#'
#' @noRd
#' @keywords internal
.assert_logical_scalar <- function(x, name) {
  if (length(x) != 1L || !is.logical(x) || is.na(x)) {
    stop(sprintf("`%s` must be TRUE or FALSE.", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Assert that a path exists on disk
#'
#' @noRd
#' @keywords internal
.assert_path_exists <- function(path, name) {
  .assert_character_scalar(path, name)
  if (!file.exists(path)) {
    stop(sprintf("`%s` does not exist: %s", name, path), call. = FALSE)
  }
  invisible(TRUE)
}

#' Assert that a value is a numeric matrix
#'
#' @noRd
#' @keywords internal
.assert_matrix <- function(x, name) {
  if (!is.matrix(x) || !is.numeric(x)) {
    stop(sprintf("`%s` must be a numeric matrix.", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Assert that a value is a non-empty numeric vector
#'
#' @noRd
#' @keywords internal
.assert_numeric_vector <- function(x, name) {
  if (!is.numeric(x) || length(x) == 0L) {
    stop(sprintf("`%s` must be a non-empty numeric vector.", name),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Assert that a value is a function
#'
#' @noRd
#' @keywords internal
.assert_function <- function(x, name) {
  if (!is.function(x)) {
    stop(sprintf("`%s` must be a function.", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Assert that a value is a data.frame or data.table
#'
#' @noRd
#' @keywords internal
.assert_data_frame <- function(x, name) {
  if (!is.data.frame(x)) {
    stop(sprintf("`%s` must be a data.frame or data.table.", name),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Assert that a value is one of an allowed set
#'
#' @noRd
#' @keywords internal
.assert_choice <- function(x, name, choices) {
  if (length(x) != 1L || !(x %in% choices)) {
    stop(
      sprintf(
        "`%s` must be one of %s; got %s.",
        name,
        paste0("\"", choices, "\"", collapse = ", "),
        deparse(x)
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Assert that two matrices have the same number of columns
#'
#' @noRd
#' @keywords internal
.assert_same_ncol <- function(a, b, name_a, name_b) {
  if (ncol(a) != ncol(b)) {
    stop(
      sprintf(
        "`%s` and `%s` must have the same number of columns; got %d and %d.",
        name_a, name_b, ncol(a), ncol(b)
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Assert that two matrices have the same number of rows
#'
#' @noRd
#' @keywords internal
.assert_same_nrow <- function(a, b, name_a, name_b) {
  if (nrow(a) != nrow(b)) {
    stop(
      sprintf(
        "`%s` and `%s` must have the same number of rows; got %d and %d.",
        name_a, name_b, nrow(a), nrow(b)
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Assert that a data.frame contains every required column
#'
#' @noRd
#' @keywords internal
.assert_required_cols <- function(x, cols, name) {
  missing_cols <- setdiff(cols, names(x))
  if (length(missing_cols) > 0L) {
    stop(
      sprintf(
        "`%s` is missing required column(s): %s.",
        name, paste(missing_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Assert that every observation is finite
#'
#' @noRd
#' @keywords internal
.check_obs_finite <- function(obs_vec, obs_names) {
  bad <- which(!is.finite(obs_vec))
  if (length(bad)) {
    .stop_input(
      sprintf(
        "`obs` must hold finite numbers (see %s). Leave out what was not observed.",
        paste(obs_names[bad[seq_len(min(5L, length(bad)))]], collapse = ", ")
      )
    )
  }
  invisible(TRUE)
}

#' Assert that a truncation threshold keeps at least one singular value
#'
#' @noRd
#' @keywords internal
.check_eigthresh <- function(x) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x <= 0 || x >= 1) {
    .stop_input("`eigthresh` must be a single positive number less than 1.")
  }
  invisible(TRUE)
}

#' Assert that a user-supplied Marquardt lambda schedule is usable
#'
#' @noRd
#' @keywords internal
.check_lambda <- function(x) {
  if (!is.numeric(x) || length(x) == 0L || !all(is.finite(x)) || any(x < 0)) {
    .stop_input("`lambda` must hold non-negative numbers.")
  }
  invisible(TRUE)
}

#' Assert that every value is a whole number of at least one
#'
#' @noRd
#' @keywords internal
.is_count <- function(x) {
  is.numeric(x) && length(x) > 0L && all(is.finite(x)) &&
    all(x >= 1) && all(x == round(x))
}

#' Read a seed argument
#'
#' @returns The seed as an integer.
#' @noRd
#' @keywords internal
.check_seed <- function(seed) {
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        seed != round(seed) || abs(seed) > .Machine$integer.max) {
    stop("`seed` must be a single integer, or NULL.", call. = FALSE)
  }
  as.integer(seed)
}

#' Warn about arguments that no longer do anything
#'
#' @noRd
#' @keywords internal
.warn_inert_arguments <- function(parcov, use_approx) {
  if (!is.null(parcov)) {
    .Deprecated(msg = paste0(
      "`parcov` is deprecated and changes nothing. The prior spread is that ",
      "of `prior_ensemble`."
    ))
  }
  if (!isTRUE(use_approx)) {
    .Deprecated(msg = paste0(
      "`use_approx` is deprecated and changes nothing. The update never had ",
      "the correction that `use_approx = FALSE` asks for."
    ))
  }
  invisible(TRUE)
}

#' Warn when the ensemble is small for the number of parameters
#'
#' Parameters that do not vary in the prior are not counted.
#'
#' @noRd
#' @keywords internal
.warn_small_ensemble <- function(par_mat, crossfit = FALSE) {
  npar <- sum(.col_sd(par_mat) > 0)
  nreal <- nrow(par_mat)
  per_par <- if (crossfit) 2.5 else 10
  if (nreal < per_par * npar) {
    .warn_class("pesto_small_ensemble_warning", sprintf(
      paste0("With %d realisations for %d parameters, the posterior ",
             "spread is likely to be %s. Use at least %d (%g per ",
             "parameter). See \"%s\" in ?pesto_ies_callback."),
      nreal, npar, if (crossfit) "unreliable" else "too narrow",
      as.integer(ceiling(per_par * npar)), per_par,
      if (crossfit) "Small ensembles" else "Ensemble size"
    ))
  }
  invisible(TRUE)
}

# The cross-fitted update estimates each fold's gain from the other folds, so
# these must hold at least two realisations.
.check_crossfit <- function(folds, nreal, obs_perturbation, inflation,
                            localisation) {
  if (is.null(folds)) return(NULL)
  if (length(folds) != 1L || !.is_count(folds) || folds < 2 || folds > nreal) {
    .stop_input(sprintf(
      paste0("`crossfit_folds` must be a whole number from 2 to the number of ",
             "realisations (%d)."), nreal
    ))
  }
  folds <- as.integer(folds)
  if (!.enough_members(nreal, folds)) {
    .stop_input(sprintf(
      paste0("%d realisations are too few for `crossfit_folds = %d`: at least ",
             "2 must remain outside every fold."), nreal, folds
    ))
  }
  clash <- c("`inflation`"[!is.null(inflation) && inflation$method != "none"],
             "`localisation`"[!is.null(localisation) &&
                                localisation$method != "none"],
             "`obs_perturbation = \"none\"`"[obs_perturbation == "none"])
  if (length(clash) > 0L) {
    .stop_input(sprintf("`crossfit_folds` cannot be combined with %s.",
                        paste(clash, collapse = " or ")))
  }
  folds
}

# Can `n` realisations be updated? Failed runs can leave fewer than folds, and
# then each realisation is a fold of its own.
.enough_members <- function(n, folds = NULL) {
  if (is.null(folds)) return(n >= 2L)
  n >= 3L && n - ceiling(n / min(folds, n)) >= 2L
}

# Random folds whose sizes differ by at most one, or NULL.
.draw_folds <- function(n, folds) {
  if (is.null(folds)) return(NULL)
  sample(rep_len(seq_len(min(folds, n)), n))
}

#' Warn when a cheaper fidelity level is assimilated
#'
#' @noRd
#' @keywords internal
.warn_low_fidelity <- function(schedule, top_level) {
  low <- sum(schedule < top_level)
  if (low > 0L) {
    .warn_class("pesto_low_fidelity_warning", sprintf(
      paste0("%d of %d updates use a fidelity level below the highest. Any ",
             "bias of that level stays in the posterior."),
      low, length(schedule)
    ))
  }
  invisible(TRUE)
}

#' Describe why no usable realisation came back
#'
#' @noRd
#' @keywords internal
.failure_note <- function(obs_mat) {
  first <- attr(obs_mat, "first_failure")
  if (is.null(first)) "" else paste(" First failure:", first)
}

#' Assert that every prior realisation is finite
#'
#' A missing or infinite prior value would be carried into the posterior.
#'
#' @noRd
#' @keywords internal
.check_prior_finite <- function(par_mat) {
  bad <- which(rowSums(!is.finite(par_mat)) > 0L)
  if (length(bad)) {
    .stop_input(
      sprintf("`prior_ensemble` must hold finite numbers (see realisation %s).",
              paste(bad[seq_len(min(5L, length(bad)))], collapse = ", "))
    )
  }
  invisible(TRUE)
}

# An error covariance in the order of `obs`: square, finite, symmetric and
# positive definite.
.check_obs_cov <- function(obs_cov, nobs, obs_names) {
  if (!is.matrix(obs_cov) || !is.numeric(obs_cov) ||
        any(dim(obs_cov) != nobs) || !all(is.finite(obs_cov))) {
    .stop_input(sprintf(
      "`obs_cov` must be a %d x %d matrix of finite numbers.", nobs, nobs
    ))
  }
  labels <- colnames(obs_cov)
  if (!is.null(rownames(obs_cov)) && !is.null(labels) &&
        !identical(rownames(obs_cov), labels)) {
    .stop_input("The row and column names of `obs_cov` must be the same.")
  }
  if (.usable_names(labels) && .usable_names(obs_names) &&
        !identical(labels, obs_names)) {
    if (setequal(labels, obs_names)) {
      i <- match(obs_names, labels)
      obs_cov <- obs_cov[i, i, drop = FALSE]
    } else {
      .warn_obs_names("`obs_cov`", labels, obs_names)
    }
  }
  obs_cov <- unname(obs_cov)
  if (!isSymmetric(obs_cov)) .stop_input("`obs_cov` must be symmetric.")
  if (inherits(try(chol(obs_cov), silent = TRUE), "try-error")) {
    .stop_input(paste0("`obs_cov` must be positive definite. Every variance ",
                       "must be above zero and no error may be an exact ",
                       "linear combination of others."))
  }
  obs_cov
}
