#' Run PEST++ IES (Iterative Ensemble Smoother)
#'
#' Executes the pestpp-ies algorithm on a PEST control file.
#' This is the primary method for ensemble-based parameter estimation
#' and uncertainty quantification.
#'
#' @param pst_file Character. Path to the .pst control file.
#' @param exe Character. Path to the pestpp-ies executable. `NULL` (the
#'   default) resolves it from `PESTPP_IES_EXE_PATH`, then `PESTPP_BIN_DIR`,
#'   then the `PATH`. PESTO does not bundle PEST++; it drives an installation
#'   you supply.
#' @param num_reals Integer or `NULL`. Number of ensemble realisations, written
#'   to the control file as `ies_num_reals`. `NULL` (the default) leaves the
#'   control file's own value alone; PEST++ uses 50 when the file has none.
#' @param noptmax Integer or `NULL`. Maximum number of iterations, written to
#'   field 1 of line 7 of the control file's `* control data` section. `NULL`
#'   (the default) leaves the control file's own value alone.
#' @param lambda_scale_fac Numeric vector or `NULL`. Lambda multipliers,
#'   written to the control file as `ies_lambda_mults`. `NULL` (the default)
#'   leaves the control file's own value, or the PEST++ default, alone.
#' @param ies_par_en Character. Path to existing parameter ensemble file.
#' @param extra_args Named list. Additional PEST++ options, written to the
#'   control file as `++key(value)` lines. Keys must be PestppOptions keys --
#'   PEST++ rejects one it does not recognise. An option the control file
#'   already sets is replaced, not duplicated.
#' @param working_dir Character. Working directory for the run.
#'   Defaults to the directory containing the .pst file.
#' @param verbose Logical. Print stdout/stderr from pestpp-ies.
#'
#' @section Failed runs and old files:
#' When pestpp-ies exits with a non-zero code, the call stops with an error of
#' class `pesto_pestpp_error`, whose `exit_code` field holds the code. Results
#' are read only from files that this run wrote or rewrote. Output of an
#' earlier run in the same directory is left in place and never returned.
#'
#' @section Observation noise:
#' PESTO runs pestpp-ies with observation noise, so that the ensemble can be read
#' as uncertainty. From version 5.2.10, pestpp-ies itself leaves the noise out
#' unless told otherwise, and its ensemble is then too narrow. PESTO sets
#' `ies_no_noise(false)` in the copy of the control file that it runs, unless
#' the control file or `extra_args` sets `ies_no_noise`. Use
#' `extra_args = list(ies_no_noise = "true")` for a run without noise.
#'
#' A control file with a `* control data keyword` section cannot take the option.
#' It runs as it is, with a warning of class `pesto_no_noise_warning` when
#' pestpp-ies leaves the noise out.
#'
#' @return A list of class `pesto_ies_result` containing:
#'   \describe{
#'     \item{phi}{data.table of objective function values per iteration}
#'     \item{par_ensemble}{Parameter ensemble of the last iteration
#'       (data.table)}
#'     \item{obs_ensemble}{Observation ensemble of the last iteration
#'       (data.table)}
#'     \item{exit_code}{Integer exit code from pestpp-ies}
#'     \item{runtime_seconds}{Total wall-clock runtime}
#'   }
#' @examples
#' \donttest{
#' if (nzchar(Sys.which("pestpp-ies"))) {
#'   pars <- data.table::data.table(
#'     parnme = c("k1", "k2"), partrans = "log", parchglim = "factor",
#'     parval1 = c(1.0, 0.5), parlbnd = c(0.01, 0.001),
#'     parubnd = c(100, 50), pargp = "hydraulic"
#'   )
#'   obs <- data.table::data.table(
#'     obsnme = c("h1", "h2"), obsval = c(1.0, 2.0),
#'     weight = c(1.0, 1.0), obgnme = "head"
#'   )
#'   pst <- create_pest_scenario(pars, obs, model_command = "echo run")
#'   tf <- tempfile(fileext = ".pst")
#'   on.exit(unlink(tf), add = TRUE)
#'   write_pst(pst, tf)
#'   # "echo run" writes no model output, so PEST++ fails and says so.
#'   tryCatch(
#'     pesto_ies(tf, num_reals = 3, noptmax = 1, verbose = FALSE),
#'     pesto_pestpp_error = function(e) e$exit_code
#'   )
#' }
#' }
#' @export
pesto_ies <- function(pst_file,
                     exe = NULL,
                     num_reals = NULL,
                     noptmax = NULL,
                     lambda_scale_fac = NULL,
                     ies_par_en = NULL,
                     extra_args = list(),
                     working_dir = NULL,
                     verbose = TRUE) {

  # Resolve paths and binary ---------------------------------------------
  pst_file <- normalizePath(pst_file, mustWork = TRUE)
  if (is.null(working_dir)) {
    working_dir <- dirname(pst_file)
  }
  exe <- .find_pestpp_exe("pestpp-ies", exe)

  # Route control variables into the control file --------------------------
  # PEST++ takes none of these on the command line; see pestpp_invocation.R.
  # `noptmax` goes to `* control data`, the rest are `++` options.
  pestpp_options <- list()
  if (!is.null(num_reals)) {
    pestpp_options$ies_num_reals <- num_reals
  }
  if (!is.null(lambda_scale_fac)) {
    pestpp_options$ies_lambda_mults <- paste(lambda_scale_fac, collapse = ",")
  }
  if (!is.null(ies_par_en)) {
    pestpp_options$ies_par_en <- ies_par_en
  }
  pestpp_options <- c(pestpp_options, extra_args)
  if (!.sets_noise(pst_file, pestpp_options)) {
    pestpp_options$ies_no_noise <- "false"
  }

  run_file <- .pesto_run_control_file(
    pst_file, working_dir,
    noptmax = noptmax, pestpp_options = pestpp_options
  )

  # Run pestpp-ies --------------------------------------------------------
  # Outputs are named after the control file PEST++ actually read, not the
  # caller's.
  base_name <- tools::file_path_sans_ext(basename(run_file))
  before <- .run_outputs(working_dir, base_name)
  t0 <- proc.time()["elapsed"]
  result <- .pesto_run_pestpp(exe, run_file, working_dir, verbose = verbose)
  runtime <- proc.time()["elapsed"] - t0
  .stop_if_pestpp_failed(result, "pestpp-ies", working_dir, base_name)

  # Parse outputs ---------------------------------------------------------
  written <- .written_since(before, .run_outputs(working_dir, base_name))
  .warn_if_no_noise(written[[".rec"]])

  output <- list(
    exit_code = result,
    runtime_seconds = as.numeric(runtime)
  )
  phi_file <- written[[".phi.actual.csv"]]
  if (!is.null(phi_file)) output$phi <- data.table::fread(phi_file)
  output$par_ensemble <- .read_ensemble_file(.last_iteration_file(written, "par"))
  output$obs_ensemble <- .read_ensemble_file(.last_iteration_file(written, "obs"))

  class(output) <- "pesto_ies_result"
  output
}

#' Run PEST++ GLM (Gauss-Levenberg-Marquardt)
#'
#' Executes the pestpp-glm algorithm for deterministic parameter estimation.
#'
#' @param pst_file Character. Path to the .pst control file.
#' @param exe Character. Path to pestpp-glm executable.
#' @param noptmax Integer or `NULL`. Maximum number of iterations. Written into
#'   the control file's `* control data` section, overriding the value there;
#'   PEST++ does not accept it as a `++` option. `NULL` (the default) leaves the
#'   file's own value alone.
#' @param extra_args Named list. Additional PEST++ options, written to the
#'   control file as `++key(value)` lines. Keys must be PestppOptions keys --
#'   PEST++ rejects one it does not recognise. An option the control file
#'   already sets is replaced, not duplicated.
#' @param working_dir Character. Working directory.
#' @param verbose Logical. Print output.
#' @return A list of class `pesto_glm_result`. A run that exits with a non-zero
#'   code stops with an error of class `pesto_pestpp_error`, and only files that
#'   this run wrote are read, as in [pesto_ies()].
#' @examples
#' \donttest{
#' if (nzchar(Sys.which("pestpp-glm"))) {
#'   pars <- data.table::data.table(
#'     parnme = c("k1", "k2"), partrans = "log", parchglim = "factor",
#'     parval1 = c(1.0, 0.5), parlbnd = c(0.01, 0.001),
#'     parubnd = c(100, 50), pargp = "hydraulic"
#'   )
#'   obs <- data.table::data.table(
#'     obsnme = c("h1", "h2"), obsval = c(1.0, 2.0),
#'     weight = c(1.0, 1.0), obgnme = "head"
#'   )
#'   pst <- create_pest_scenario(pars, obs, model_command = "echo run")
#'   tf <- tempfile(fileext = ".pst")
#'   on.exit(unlink(tf), add = TRUE)
#'   write_pst(pst, tf)
#'   # "echo run" writes no model output, so PEST++ fails and says so.
#'   tryCatch(
#'     pesto_glm(tf, noptmax = 1, verbose = FALSE),
#'     pesto_pestpp_error = function(e) e$exit_code
#'   )
#' }
#' }
#' @export
pesto_glm <- function(pst_file,
                     exe = NULL,
                     noptmax = NULL,
                     extra_args = list(),
                     working_dir = NULL,
                     verbose = TRUE) {

  # Resolve paths and binary ---------------------------------------------
  pst_file <- normalizePath(pst_file, mustWork = TRUE)
  if (is.null(working_dir)) working_dir <- dirname(pst_file)
  exe <- .find_pestpp_exe("pestpp-glm", exe)

  # Route control variables into the control file --------------------------
  run_file <- .pesto_run_control_file(
    pst_file, working_dir,
    noptmax = noptmax, pestpp_options = extra_args
  )

  # Run pestpp-glm --------------------------------------------------------
  base_name <- tools::file_path_sans_ext(basename(run_file))
  before <- .run_outputs(working_dir, base_name)
  t0 <- proc.time()["elapsed"]
  result <- .pesto_run_pestpp(exe, run_file, working_dir, verbose = verbose)
  runtime <- proc.time()["elapsed"] - t0
  .stop_if_pestpp_failed(result, "pestpp-glm", working_dir, base_name)

  # Parse outputs ---------------------------------------------------------
  written <- .written_since(before, .run_outputs(working_dir, base_name))

  output <- list(
    exit_code       = result,
    runtime_seconds = as.numeric(runtime)
  )

  # Parse .iobj file (iteration objective function)
  iobj_file <- written[[".iobj"]]
  if (!is.null(iobj_file)) {
    output$iterations <- data.table::fread(iobj_file)
  }

  # Parse .par file
  par_file <- written[[".par"]]
  if (!is.null(par_file)) {
    par_lines <- readLines(par_file)[-1]  # skip header "single point"
    par_dt <- data.table::fread(text = par_lines, header = FALSE,
                                 col.names = c("parnme", "parval", "scale", "offset"))
    output$parameters <- par_dt
  }

  # Parse .rei file (residuals)
  rei_file <- written[[".rei"]]
  if (!is.null(rei_file)) {
    output$residuals_file <- rei_file
  }

  # Parse .jco file (Jacobian)
  jco_file <- written[[".jco"]]
  if (!is.null(jco_file)) {
    output$jacobian_file <- jco_file
  }

  class(output) <- "pesto_glm_result"
  output
}

#' Run PEST++ SWP (Parametric Sweep)
#'
#' Executes pestpp-swp for embarrassingly parallel model runs across
#' a parameter ensemble.
#'
#' @param pst_file Character. Path to the .pst control file.
#' @param par_ensemble data.frame, or path to a CSV or PEST++ binary file.
#'   Parameter ensemble. It is written to `sweep_in.csv` in `working_dir`, and
#'   the results to `sweep_out.csv`, whatever names the control file gives.
#' @param exe Character. Path to pestpp-swp executable.
#' @param working_dir Character. Working directory.
#' @param verbose Logical. Print output.
#' @return A list whose `results` holds the outputs of each realisation. A
#'   failed run is an error of class `pesto_pestpp_error`, as in [pesto_ies()].
#' @examples
#' \donttest{
#' if (nzchar(Sys.which("pestpp-swp"))) {
#'   pars <- data.table::data.table(
#'     parnme = c("k1", "k2"), partrans = "log", parchglim = "factor",
#'     parval1 = c(1.0, 0.5), parlbnd = c(0.01, 0.001),
#'     parubnd = c(100, 50), pargp = "hydraulic"
#'   )
#'   obs <- data.table::data.table(
#'     obsnme = c("h1", "h2"), obsval = c(1.0, 2.0),
#'     weight = c(1.0, 1.0), obgnme = "head"
#'   )
#'   pst <- create_pest_scenario(pars, obs, model_command = "echo run")
#'   tf <- tempfile(fileext = ".pst")
#'   on.exit(unlink(tf), add = TRUE)
#'   write_pst(pst, tf)
#'   par_ens <- data.table::data.table(
#'     real_name = c("r1", "r2", "r3"),
#'     k1 = c(0.8, 1.0, 1.2),
#'     k2 = c(0.4, 0.5, 0.6)
#'   )
#'   tryCatch(
#'     pesto_sweep(tf, par_ensemble = par_ens, verbose = FALSE),
#'     pesto_pestpp_error = function(e) e$exit_code
#'   )
#' }
#' }
#' @export
pesto_sweep <- function(pst_file,
                       par_ensemble,
                       exe = NULL,
                       working_dir = NULL,
                       verbose = TRUE) {

  # Resolve paths and binary ---------------------------------------------
  pst_file <- normalizePath(pst_file, mustWork = TRUE)
  if (is.null(working_dir)) working_dir <- dirname(pst_file)
  exe <- .find_pestpp_exe("pestpp-swp", exe)

  # Materialise the parameter ensemble for the binary --------------------
  sweep_in <- file.path(working_dir, "sweep_in.csv")
  if (!is.data.frame(par_ensemble)) {
    .assert_path_exists(par_ensemble, "par_ensemble")
    if (tolower(tools::file_ext(par_ensemble)) != "csv") {
      par_ensemble <- .read_ensemble_file(par_ensemble)
    }
  }
  if (is.data.frame(par_ensemble)) {
    data.table::fwrite(par_ensemble, sweep_in)
  } else {
    if (normalizePath(par_ensemble) != normalizePath(sweep_in,
                                                     mustWork = FALSE)) {
      file.copy(par_ensemble, sweep_in, overwrite = TRUE)
    }
  }

  # Run pestpp-swp --------------------------------------------------------
  # Runs in `working_dir`: the control file is passed by basename, and both
  # `sweep_in.csv` and the `sweep_out.csv` read back below are resolved by
  # PEST++ against its own working directory.
  run_file <- .pesto_sweep_control_file(pst_file, working_dir)
  before <- .run_outputs(working_dir, "sweep_out")
  t0 <- proc.time()["elapsed"]
  result <- .pesto_run_pestpp(exe, run_file, working_dir, verbose = verbose)
  runtime <- proc.time()["elapsed"] - t0
  .stop_if_pestpp_failed(result, "pestpp-swp", working_dir,
                         tools::file_path_sans_ext(basename(run_file)))

  # Parse outputs ---------------------------------------------------------
  output <- list(
    exit_code       = result,
    runtime_seconds = as.numeric(runtime)
  )

  written <- .written_since(before, .run_outputs(working_dir, "sweep_out"))
  sweep_out <- written[[".csv"]]
  if (!is.null(sweep_out)) {
    output$results <- data.table::fread(sweep_out)
  }

  class(output) <- "pesto_sweep_result"
  output
}

#' Run PEST++ SEN (Global Sensitivity Analysis)
#'
#' Executes pestpp-sen for Morris or Sobol sensitivity analysis.
#'
#' @param pst_file Character. Path to the .pst control file.
#' @param method Character. `"morris"` or `"sobol"`. Selects the algorithm by
#'   setting the `GSA_METHOD` option in the control file; pestpp-sen defaults
#'   to Morris, so without this the result would carry the requested label
#'   whatever was actually computed.
#' @param exe Character. Path to pestpp-sen executable.
#' @param extra_args Named list. Additional options.
#' @param working_dir Character. Working directory.
#' @param verbose Logical. Print output.
#' @return A list of class `pesto_sen_result`. `sensitivity` is a data.table.
#'   For `method = "morris"` it has one row per parameter, for the objective
#'   function. For `method = "sobol"` it has one row per output and parameter,
#'   with the first-order index `s_i` and the total index `st_i`; the output
#'   `phi` is the objective function. A failed run is an error of class
#'   `pesto_pestpp_error`, as in [pesto_ies()].
#' @examples
#' \donttest{
#' if (nzchar(Sys.which("pestpp-sen"))) {
#'   pars <- data.table::data.table(
#'     parnme = c("k1", "k2"), partrans = "log", parchglim = "factor",
#'     parval1 = c(1.0, 0.5), parlbnd = c(0.01, 0.001),
#'     parubnd = c(100, 50), pargp = "hydraulic"
#'   )
#'   obs <- data.table::data.table(
#'     obsnme = c("h1", "h2"), obsval = c(1.0, 2.0),
#'     weight = c(1.0, 1.0), obgnme = "head"
#'   )
#'   pst <- create_pest_scenario(pars, obs, model_command = "echo run")
#'   tf <- tempfile(fileext = ".pst")
#'   on.exit(unlink(tf), add = TRUE)
#'   write_pst(pst, tf)
#'   tryCatch(
#'     pesto_sensitivity(tf, method = "morris", verbose = FALSE),
#'     pesto_pestpp_error = function(e) e$exit_code
#'   )
#' }
#' }
#' @export
pesto_sensitivity <- function(pst_file,
                             method = c("morris", "sobol"),
                             exe = NULL,
                             extra_args = list(),
                             working_dir = NULL,
                             verbose = TRUE) {

  # Resolve paths and binary ---------------------------------------------
  method <- match.arg(method)
  pst_file <- normalizePath(pst_file, mustWork = TRUE)
  if (is.null(working_dir)) working_dir <- dirname(pst_file)
  exe <- .find_pestpp_exe("pestpp-sen", exe)

  # Route control variables into the control file --------------------------
  # `method` selects the global-sensitivity algorithm via the GSA_METHOD
  # PestppOptions key; without it pestpp-sen runs its default (MORRIS) and the
  # result would carry the caller's label regardless of what was computed.
  run_file <- .pesto_run_control_file(
    pst_file, working_dir,
    pestpp_options = c(list(gsa_method = toupper(method)), extra_args)
  )

  # Run pestpp-sen --------------------------------------------------------
  base_name <- tools::file_path_sans_ext(basename(run_file))
  before <- .run_outputs(working_dir, base_name)
  t0 <- proc.time()["elapsed"]
  result <- .pesto_run_pestpp(exe, run_file, working_dir, verbose = verbose)
  runtime <- proc.time()["elapsed"] - t0
  .stop_if_pestpp_failed(result, "pestpp-sen", working_dir, base_name)

  # Parse outputs ---------------------------------------------------------
  output <- list(
    exit_code       = result,
    runtime_seconds = as.numeric(runtime),
    method          = method
  )

  written <- .written_since(before, .run_outputs(working_dir, base_name))
  msn_file <- written[[".msn"]]
  if (!is.null(msn_file)) {
    output$sensitivity <- data.table::fread(msn_file)
  }
  if (method == "sobol") {
    output$sensitivity <- .read_sobol(written[[".sobol.si.csv"]],
                                      written[[".sobol.sti.csv"]])
  }

  class(output) <- "pesto_sen_result"
  output
}


#' Environment-variable name holding a PEST++ tool's path
#'
#' `pestpp-ies` maps to `PESTPP_IES_EXE_PATH`, and so on for the rest of the
#' suite.
#'
#' @param name Name of the executable (e.g., "pestpp-ies").
#' @return The environment-variable name, as a string.
#' @keywords internal
#' @noRd
.pestpp_exe_env_var <- function(name) {
  paste0(toupper(gsub("-", "_", name, fixed = TRUE)), "_EXE_PATH")
}

#' Find a PEST++ executable
#'
#' Resolution order: the `user_path` argument, the per-tool environment
#' variable (e.g. `PESTPP_IES_EXE_PATH`), `PESTPP_BIN_DIR`, then the system
#' `PATH`. PESTO bundles no binaries.
#'
#' @param name Name of the executable (e.g., "pestpp-ies").
#' @param user_path User-specified path (overrides the search).
#' @return Path to the executable. Errors if it cannot be resolved.
#' @keywords internal
#' @noRd
.find_pestpp_exe <- function(name, user_path = NULL) {
  if (!is.null(user_path)) {
    if (!file.exists(user_path)) {
      stop(
        sprintf("Executable not found: %s", user_path),
        call. = FALSE
      )
    }
    return(normalizePath(user_path))
  }

  # Per-tool environment variable, e.g. PESTPP_IES_EXE_PATH -------------
  # PEST++ ships no installer and is not on PATH by default, so pointing at
  # it by environment variable is the normal way to run it from R. These are
  # the names already used by the benchmark harness and `~/.Renviron`.
  env_exe <- Sys.getenv(.pestpp_exe_env_var(name), unset = "")
  if (nzchar(env_exe) && file.exists(env_exe)) {
    return(normalizePath(env_exe))
  }

  # Whole-suite bin directory -------------------------------------------
  bin_dir <- Sys.getenv("PESTPP_BIN_DIR", unset = "")
  if (nzchar(bin_dir)) {
    candidate <- file.path(bin_dir, name)
    if (file.exists(candidate)) {
      return(normalizePath(candidate))
    }
  }

  # PATH ----------------------------------------------------------------
  sys_exe <- Sys.which(name)
  if (nchar(sys_exe) > 0) {
    return(unname(sys_exe))
  }

  stop(
    sprintf(
      paste0(
        "Cannot find the %s executable. Either:\n",
        "  1. set %s to the binary, or\n",
        "  2. set PESTPP_BIN_DIR to the directory holding the PEST++ ",
        "binaries, or\n",
        "  3. put %s on your PATH, or\n",
        "  4. pass the path via the `exe` argument.\n",
        "PESTO does not bundle PEST++; it drives an installation you supply."
      ),
      name, .pestpp_exe_env_var(name), name
    ),
    call. = FALSE
  )
}

#' Is a PEST++ Executable Available?
#'
#' A non-erroring capability probe for a PEST++ family executable. It is the
#' documented way for examples, vignettes, and conditional tests to skip
#' gracefully when no binary is installed: every PESTO algorithm runs natively
#' in R, so the external binaries are needed only for the optional
#' cross-checking and `.pst`-file paths.
#'
#' The probe resolves the executable exactly as [pesto_ies()] and friends do --
#' the per-tool environment variable (e.g. `PESTPP_IES_EXE_PATH`), then
#' `PESTPP_BIN_DIR`, then the system `PATH` -- but never throws. PESTO bundles
#' no binaries: PEST++ ships no installer and is not on the `PATH` by default,
#' so pointing at an existing install by environment variable is the normal
#' way to reach it from R.
#'
#' @param which Character scalar naming the executable to probe. Defaults to
#'   `"pestpp-ies"`; any PEST++ tool name is accepted, e.g. `"pestpp-glm"`,
#'   `"pestpp-swp"`, `"pestpp-sen"`.
#' @return A length-one logical: `TRUE` if the named executable is resolvable,
#'   `FALSE` otherwise. Never errors.
#' @examples
#' # FALSE on a machine without PEST++ installed -- and that is fine:
#' pestpp_available()
#' pestpp_available("pestpp-glm")
#' @seealso [pesto_ies()], [pesto_glm()]
#' @export
pestpp_available <- function(which = "pestpp-ies") {
  if (!is.character(which) || length(which) != 1L || is.na(which) ||
      !nzchar(which)) {
    stop("`which` must be a single non-empty executable name.", call. = FALSE)
  }
  found <- tryCatch(
    .find_pestpp_exe(which, NULL),
    error = function(e) ""
  )
  nzchar(found)
}

#' Run IES with an In-Process R Callback Forward Model
#'
#' Drives an Iterative Ensemble Smoother entirely in R, using a user-supplied
#' forward model callable instead of the PEST++ `.pst`-file invocation cycle.
#' Each iteration:
#'
#' 1. Evaluates `forward_model(par_ensemble)` to obtain simulated observations.
#' 2. Forms parameter / observation anomalies and residuals.
#' 3. Calls the C++ kernel [ensemble_solution()] (GLM form, Chen & Oliver 2013)
#'    to compute an `nreal x npar` upgrade.
#' 4. Adds the upgrade to the current ensemble.
#'
#' The classic `.pst`-file path remains available via [pesto_ies()] for full
#' PEST++ compatibility. Use this callback driver when the forward model is
#' itself an R function (e.g. an `apsimx` wrapper from [apsim_callback()],
#' a Python bridge, or a synthetic test problem) and the per-realisation
#' file-I/O overhead of the `.pst` path is the bottleneck.
#'
#' Phase-1 behaviour: single lambda per iteration (or a user-supplied schedule).
#' A line-search over `ies_lambda_mults` matching `pestpp-ies` is a planned
#' Phase-2 enhancement; for the common case of a well-behaved forward model
#' with `lambda = 1`, the GLM update reduces phi reliably (see vignette
#' `apsim-callback`).
#'
#' @section Posterior spread and observation perturbation:
#' An ensemble smoother that assimilates the same, unperturbed observation
#' vector into every realisation does not return a posterior sample. Every
#' member feels an identical data pull, so the between-member spread is only
#' the prior variance the update failed to remove, and it does not shrink
#' towards the right answer as the ensemble grows. PESTO's default therefore
#' gives realisation \eqn{j} its own perturbed data,
#' \deqn{d_j = d + \sqrt{\alpha_k}\,e_j, \qquad e_j \sim N(0, C_D),}
#' and, because an iterative smoother assimilates the *same* data at every
#' step, inflates the measurement covariance by \eqn{\alpha_k} subject to
#' \eqn{\sum_k 1/\alpha_k = 1} so that exactly one likelihood is
#' assimilated in total. That is the ensemble smoother with multiple data
#' assimilation (ES-MDA) of Emerick & Reynolds (2013); the update step is
#' \deqn{m_j \leftarrow m_j + C_{MD}(C_{DD} + \alpha_k C_D)^{-1}
#'       (d + \sqrt{\alpha_k}\,e_j - g(m_j)).}
#' PESTO's GLM kernel already computes that form: with \eqn{C_D = W^{-2}}
#' the Marquardt damping and the MDA inflation are the same number,
#' \eqn{\alpha_k = \lambda_k + 1}, so the lambda schedule is derived from
#' `mda_alpha` rather than set independently.
#'
#' On a linear-Gaussian problem the resulting ensemble covariance matches the
#' closed-form conjugate posterior when the ensemble is large (see *Ensemble
#' size*). The reported `phi` is unaffected: it is
#' always computed against the unperturbed observations, so it remains the fit
#' to the data the user supplied.
#'
#' `obs_perturbation = "none"` restores the unperturbed update. It is the
#' right choice when a single best-fit parameter vector is wanted and the
#' spread will be discarded, and the wrong choice for anything that reads the
#' ensemble as uncertainty.
#'
#' @section Ensemble size:
#' The posterior spread is reliable only when the ensemble is large for the
#' number of parameters. In linear tests with a known posterior and 20
#' parameters, 50 realisations gave intervals that were 16 to 20% too narrow:
#' nominal 90% intervals contained the true value 75 to 82% of the time, against
#' about 87% for 50 draws from the exact posterior. With 10 realisations per
#' parameter the coverage was 3 percentage points below that of exact draws.
#' Below 10 the call gives a warning of class `pesto_small_ensemble_warning`. With more parameters than realisations the
#' spread is not usable: 100 parameters and 50 realisations gave coverage
#' between 14 and 57%.
#'
#' @section Small ensembles:
#' With few realisations the ordinary update makes the posterior too narrow, because
#' each realisation helps to estimate its own correction. `crossfit_folds = 5`
#' splits the realisations into five random folds at each iteration, and corrects
#' each fold with an estimate from the other four (Houtekamer and Mitchell 1998;
#' Buehner 2020). It needs no extra model runs.
#'
#' In 999 simulated crop seasons with 7 parameters and 25 realisations, nominal
#' 90% intervals contained the true value 84% of the time, against 65% without the
#' option. For 25 draws from the exact posterior it was also 84%, as so few draws
#' cannot locate the ends of a 90% interval well.
#'
#' Use it with about 2.5 to 7 realisations per parameter. In that range the
#' intervals were on average 12 to 20% wider than those of the exact posterior.
#' From 10 per parameter the ordinary update is enough. Below 2.5 the call gives a
#' warning of class `pesto_small_ensemble_warning`, and a parameter that the data do
#' not inform can get an interval wider than its prior. The option cannot be
#' combined with `inflation`, `localisation` or `obs_perturbation = "none"`.
#'
#' @section Correlated errors:
#' `obs_sd` treats the observation errors as independent. Repeated measurements of
#' one plot often have correlated errors, and treating them as independent makes the
#' posterior too narrow. `obs_cov` takes the covariance matrix of the errors instead,
#' and `phi` is then computed with it. PESTO does not estimate the matrix. A
#' diagonal matrix gives the same result as `obs_sd`. A matrix with correlations
#' cannot be combined with `localisation`.
#'
#' In 400 simulated crop seasons with 50 realisations and the ordinary update, each
#' value was read five times with an error correlation of 0.8. Nominal 90% intervals contained the true
#' value 78% of the time with `obs_cov`, and 59% when the correlation was ignored.
#' With a single independent reading of each value they did so 80% of the time. The
#' small loss with `obs_cov` (2 percentage points, standard error 1) may be chance.
#'
#' @section Multi-fidelity:
#' When `forward_model` is a [pesto_multifidelity_model()], `fidelity_schedule`
#' gives the level each iteration evaluates. The last entry is repeated when
#' there are fewer entries than iterations. By default every iteration uses the
#' highest level.
#'
#' Mixing levels is experimental. Each iteration assimilates a share of the
#' data, so the bias of a cheap level stays in the posterior even when the last
#' iteration uses the highest level, and the spread does not show it. A
#' schedule that uses a lower level gives a warning of class
#' `pesto_low_fidelity_warning`. The returned `obs_ensemble` is always computed
#' at the highest level.
#'
#' @section Observation names:
#' When `obs` and the columns of the model output carry the same names, they
#' are matched by name, whatever their order. When both are named and the names
#' differ, they are matched by position, with a warning of class
#' `pesto_obs_names_warning`. A named `obs_sd` follows the same rule.
#'
#' @section Refused inputs:
#' A `prior_ensemble` with fewer than two realisations or with values that are
#' not finite, an `obs` with missing or infinite values, and an `obs_sd` that is
#' not positive or has the wrong length, stop the call with an error of class `pesto_input_error`, which
#' [tryCatch()] can handle by name.
#'
#' @param forward_model One of: a function with signature
#'   `function(theta) -> obs` (where `theta` is an `nreal x npar` numeric
#'   matrix and `obs` an `nreal x nobs` numeric matrix); a
#'   [pesto_forward_model()] (the typed contract object, e.g. one carrying a
#'   `parallel = "multicore"` evaluation strategy); or a
#'   [pesto_multifidelity_model()] (then see `fidelity_schedule`). A bare
#'   function is auto-wrapped via [as_forward_model()] with this call's
#'   `on_failure`. Failed realisations may return rows of `NA`; the driver
#'   tolerates them (see `on_failure`). To run realisations in parallel, pass a
#'   `pesto_forward_model` built with `parallel = "multicore"` rather than a
#'   bare function.
#' @param prior_ensemble Matrix or data.table, `nreal x npar`. Columns are
#'   parameters; a `real_name` column is ignored, and the result numbers the
#'   realisations `real_1`, `real_2` and so on, in the same order. Column names
#'   supply parameter names. To add **new** observations to an earlier
#'   calibration, pass the parameter columns of its `par_ensemble` as the prior.
#'   Do not do this with the same observations: they would be counted twice, and
#'   the posterior would be too narrow.
#' @param obs Named numeric vector. Target observations. Missing or infinite
#'   values are refused; leave out an observation that was not made.
#' @param obs_sd Numeric scalar or vector of length `nobs`. Observation
#'   standard deviation(s); the IES weights are `1/obs_sd`. Leave it out when
#'   you give `obs_cov`.
#' @param noptmax Integer. Number of IES iterations (default 4).
#' @param lambda Numeric scalar or vector. Marquardt lambda per iteration.
#'   A scalar is recycled; a vector shorter than `noptmax` is right-padded
#'   with its last value (default 1.0). Under the default
#'   `obs_perturbation = "mda"` the Marquardt damping *is* the ES-MDA
#'   inflation (`alpha = lambda + 1`), so supplying `lambda` there fixes the
#'   inflation schedule and it must satisfy `sum(1 / (lambda + 1)) == 1`; if
#'   it does not, the call errors rather than returning a mis-calibrated
#'   posterior. Leave `lambda` alone and use `mda_alpha` to choose the
#'   schedule in its natural units.
#' @param obs_perturbation Character, `"mda"` (default) or `"none"`. How the
#'   observations enter the update. See *Posterior spread and observation
#'   perturbation*. `"mda"` gives each realisation its own perturbed data
#'   vector under the ensemble-smoother-with-multiple-data-assimilation
#'   scheme, which is what makes the returned ensemble a posterior sample.
#'   `"none"` assimilates the same unperturbed vector into every
#'   realisation: the ensemble *mean* still converges to the maximum a
#'   posteriori fit, but the spread is not a posterior spread and must not be
#'   read as uncertainty.
#' @param mda_alpha Numeric vector or `NULL`. The ES-MDA inflation schedule
#'   \eqn{\alpha_k}, one entry per iteration (recycled / right-padded).
#'   `NULL` (default) uses the uniform schedule \eqn{\alpha_k = }`noptmax`
#'   of Emerick & Reynolds (2013). Any schedule must satisfy
#'   \eqn{\sum_k 1/\alpha_k = 1}; the Marquardt lambda schedule is then
#'   derived as \eqn{\lambda_k = \alpha_k - 1}. Only meaningful when
#'   `obs_perturbation = "mda"`.
#' @param seed Integer or `NULL`. When supplied, `set.seed(seed)` is called
#'   once before the run (so it advances the session stream exactly as a
#'   direct `set.seed()` would) and the value is recorded on the result, from
#'   where [as_manifest()] carries it into the manifest's `seed` slot. `NULL`
#'   (default) draws the observation noise from the session stream and records
#'   `NA`; reproducibility is then the caller's own `set.seed()`.
#' @param crossfit_folds Integer or `NULL`. The number of folds of the
#'   cross-fitted update, for example 5. `NULL` (default) uses the ordinary
#'   update. See *Small ensembles*.
#' @param obs_cov Covariance matrix of the observation errors (`nobs x nobs`), or
#'   `NULL` (default). Give it in place of `obs_sd` when errors are correlated.
#'   See *Correlated errors*.
#' @param phi_tol Numeric scalar or `NULL`. Optional convergence tolerance:
#'   when non-`NULL`, iteration stops early once the relative reduction in the
#'   mean objective function (phi) between successive iterations falls below
#'   `phi_tol` -- the phi-reduction stopping rule of White (2018). A rise in phi
#'   does not count as convergence, and the run continues. `NULL`
#'   (default) runs the full `noptmax` iterations, leaving the update
#'   byte-identical to the unchecked smoother. Use a smaller `phi_tol` to
#'   demand more iterations, a larger one to stop sooner. Note that stopping
#'   early truncates the ES-MDA schedule, so under `obs_perturbation = "mda"`
#'   less than one likelihood is assimilated and the posterior comes back too
#'   *wide*; the driver warns when this happens.
#' @param fidelity_schedule Integer vector or `NULL`. Only consulted when
#'   `forward_model` is a [pesto_multifidelity_model()]: the fidelity level to
#'   evaluate at each iteration (recycled / right-padded to `noptmax`). `NULL`
#'   (default) uses the highest fidelity every iteration. Ignored otherwise.
#' @param parcov Deprecated: it changes nothing and gives a warning. The prior
#'   spread is that of `prior_ensemble`.
#' @param eigthresh Numeric. Singular values below this fraction of the largest
#'   are dropped (default 1e-6). Must be less than 1.
#' @param use_approx Deprecated: `FALSE` changes nothing and gives a warning.
#' @param inflation A [pesto_inflation()] specification, or `NULL` (default)
#'   for no covariance inflation. Read *When to use it* in
#'   [pesto_inflation()] first: with fewer parameters than realisations,
#'   inflation can make the posterior several times too wide.
#' @param localisation A [pesto_localisation()] specification, or `NULL`
#'   (default) for no localisation. The same caution applies; see
#'   [pesto_localisation()].
#' @param on_failure Character. `"na"` (default) leaves failed realisations
#'   out of the ensemble, lists them in `missed_update` and warns; `"stop"`
#'   aborts on any failure. A run fails when any of its outputs is missing or
#'   infinite.
#' @param verbose Logical. Print per-iteration phi summaries.
#' @return A list of class `c("pesto_ies_callback_result", "pesto_ies_result")`
#'   with components:
#'   \describe{
#'     \item{phi}{data.table of per-realisation phi by iteration, computed
#'       before that iteration's update. The phi of the returned ensemble is
#'       not in it.}
#'     \item{par_ensemble}{Final parameter ensemble (data.table), without the
#'       realisations in `missed_update`. `real_name` keeps their numbers in
#'       `prior_ensemble`.}
#'     \item{obs_ensemble}{Model output of `par_ensemble` (data.table). A run
#'       that fails at this last step is a row of `NA`.}
#'     \item{obs_perturbation}{Assimilation-scheme provenance:
#'       `scheme` (`"mda"` or `"none"`), the realised ES-MDA inflation
#'       schedule `alpha`, the run `seed` (`NA` when none was supplied), and
#'       `obs_noise` -- the `nobs x nreal` noise ensemble of the final
#'       assimilation step (`NULL` under `"none"`). It also has `crossfit_folds`
#'       when that was given, and `obs_cov` when it has correlations.}
#'     \item{iterations}{List of per-iteration metadata: `lambda`,
#'       `mda_alpha`, `mean_phi`,
#'       `n_failures`, and the dispersion diagnostics `spread_ess` /
#'       `spread_ess_ratio` ([ensemble_spread_ess()]), plus
#'       `inflation_method` / `inflation_factor` / `retention` and
#'       `localisation` / `loc_threshold` / `loc_frac_active` when those
#'       countermeasures are active.}
#'     \item{runtime_seconds}{Total wall-clock runtime.}
#'     \item{n_forward_evals}{Total number of realisation-level forward
#'       evaluations across all iterations (including the final refresh).}
#'     \item{failure_rate}{Fraction of forward evaluations that failed, that is
#'       returned a missing or infinite value.}
#'     \item{n_failures}{Total number of realisation-level evaluations that
#'       failed, including the last run of the returned ensemble.}
#'     \item{missed_update}{Rows of `prior_ensemble` whose model run failed
#'       before an update. They cannot become posterior draws, so they leave
#'       the ensemble at that point. When there are any, the call gives a
#'       warning of class `pesto_missed_update_warning`.}
#'     \item{converged}{Logical: `TRUE` if the run stopped early on the
#'       `phi_tol` convergence criterion; `FALSE` when `phi_tol` is `NULL` or
#'       the full `noptmax` was reached.}
#'     \item{n_iterations}{Number of IES iterations actually run (fewer than
#'       `noptmax` if the convergence checker stopped the run early).}
#'     \item{fidelity}{For a [pesto_multifidelity_model()] run, a provenance
#'       list `list(type, schedule, final_level, n_levels, costs)` recording the
#'       realised per-iteration fidelity schedule; `NULL` for a single-fidelity
#'       run. Consumed by [as_manifest()] to populate the manifest contract.}
#'   }
#' @references
#' Buehner, M. (2020). Local ensemble transform Kalman filter with cross
#' validation. *Monthly Weather Review*, 148(6), 2265--2282.
#'
#' Chen, Y. & Oliver, D.S. (2013). Levenberg-Marquardt forms of the
#' iterative ensemble smoother for efficient history matching and
#' uncertainty quantification. *Computational Geosciences*, 17(4), 689--703.
#'
#' Emerick, A.A. & Reynolds, A.C. (2013). Ensemble smoother with multiple
#' data assimilation. *Computers & Geosciences*, 55, 3--15.
#'
#' Evensen, G. (2018). Analysis of iterative ensemble smoothers for solving
#' inverse problems. *Computational Geosciences*, 22(3), 885--908.
#'
#' Houtekamer, P.L. & Mitchell, H.L. (1998). Data assimilation using an
#' ensemble Kalman filter technique. *Monthly Weather Review*, 126(3), 796--811.
#'
#' White, J.T. (2018). A model-independent iterative ensemble smoother for
#' efficient history-matching and uncertainty quantification in very high
#' dimensions. *Environmental Modelling & Software*, 109, 191--201.
#' @seealso [pesto_ies()] for the `.pst`-file path; [apsim_callback()]
#'   for the apsimx adapter.
#' @export
#' @examples
#' # Linear-Gaussian recovery toy
#' set.seed(1)
#' npar <- 3; nobs <- 6; nreal <- 80
#' G <- matrix(rnorm(nobs * npar), nobs, npar)
#' theta_true <- c(1.0, -0.5, 2.0)
#' y <- as.numeric(G %*% theta_true) + rnorm(nobs, sd = 0.05)
#' f <- function(theta) theta %*% t(G)
#' prior <- matrix(rnorm(nreal * npar), nreal, npar,
#'                 dimnames = list(NULL, paste0("p", 1:npar)))
#' fit <- pesto_ies_callback(
#'   forward_model = f, prior_ensemble = prior,
#'   obs = setNames(y, paste0("o", 1:nobs)), obs_sd = 0.05,
#'   noptmax = 5, verbose = FALSE
#' )
#' colMeans(as.matrix(fit$par_ensemble[, -1]))  # should approach theta_true
pesto_ies_callback <- function(forward_model,
                               prior_ensemble,
                               obs,
                               obs_sd,
                               noptmax = 4L,
                               lambda = 1.0,
                               fidelity_schedule = NULL,
                               parcov = NULL,
                               eigthresh = 1e-6,
                               use_approx = TRUE,
                               inflation = NULL,
                               localisation = NULL,
                               on_failure = c("na", "stop"),
                               verbose = TRUE,
                               phi_tol = NULL,
                               obs_perturbation = c("mda", "none"),
                               mda_alpha = NULL,
                               seed = NULL,
                               crossfit_folds = NULL,
                               obs_cov = NULL) {

  # Validate inputs -----------------------------------------------------
  lambda_supplied <- !missing(lambda)
  on_failure <- match.arg(on_failure)
  obs_perturbation <- .check_obs_perturbation(obs_perturbation)
  .check_pesto_ies_callback_inputs(forward_model, noptmax, eigthresh)
  .check_inflation(inflation)
  .check_localisation(localisation)
  .check_lambda(lambda)
  .warn_inert_arguments(parcov, use_approx)
  noptmax <- as.integer(noptmax)
  if (!is.null(phi_tol)) .assert_positive_scalar(phi_tol, "phi_tol")
  if (obs_perturbation == "none" && !is.null(mda_alpha)) {
    stop(
      paste0("`mda_alpha` is only meaningful when ",
             "`obs_perturbation = \"mda\"`."),
      call. = FALSE
    )
  }

  # Coerce prior ensemble -----------------------------------------------
  if (data.table::is.data.table(prior_ensemble) ||
      is.data.frame(prior_ensemble)) {
    par_names_local <- setdiff(names(prior_ensemble), "real_name")
    par_mat <- as.matrix(
      data.table::as.data.table(prior_ensemble)[, par_names_local, with = FALSE]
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
  crossfit_folds <- .check_crossfit(crossfit_folds, nreal, obs_perturbation,
                                    inflation, localisation)
  if (obs_perturbation == "mda") {
    .warn_small_ensemble(par_mat, crossfit = !is.null(crossfit_folds))
  }
  # NOTE: an `nreal <= npar` structural guard was considered here as the
  # "over-determination guard" reliability gate and deliberately dropped --
  # PESTO's own srr-audited test-edge-conditions.R::G5.8d exercises exactly
  # this regime (npar=10, nreal=3) as a *supported* capability (SVD
  # truncation keeps the update finite), and DESCRIPTION advertises
  # "highly-parameterised problems" as a design goal. A dimension-ratio
  # guard here would silently withdraw a validated capability rather than
  # decline an untrustworthy one. See PESTO_refusals.md (P-08 completion
  # report) for the fuller rationale and the follow-up this leaves open.

  # Coerce observations -------------------------------------------------
  obs_vec <- as.numeric(obs)
  obs_names_local <- names(obs)
  if (is.null(obs_names_local)) {
    obs_names_local <- paste0("obs", seq_along(obs_vec))
  }
  nobs <- length(obs_vec)
  .check_obs_finite(obs_vec, obs_names_local)

  # Correlated errors: `whiten` turns outputs and data into ones with
  # independent unit errors, which the update then sees.
  whiten <- NULL
  if (!is.null(obs_cov)) {
    if (!missing(obs_sd)) {
      .stop_input("Give `obs_sd` or `obs_cov`, not both.")
    }
    obs_cov <- .check_obs_cov(obs_cov, nobs, names(obs))
    obs_sd <- sqrt(diag(obs_cov))
    if (any(obs_cov[upper.tri(obs_cov)] != 0)) {
      if (!is.null(localisation) && localisation$method != "none") {
        .stop_input(paste0("`localisation` cannot be combined with an ",
                           "`obs_cov` that has correlations."))
      }
      whiten <- chol(obs_cov)
    }
  }
  obs_sd_vec <- as.numeric(.align_obs_sd(obs_sd, names(obs)))
  if (length(obs_sd_vec) == 1L) obs_sd_vec <- rep(obs_sd_vec, nobs)
  if (length(obs_sd_vec) != nobs || anyNA(obs_sd_vec) ||
        any(obs_sd_vec <= 0)) {
    .stop_input("`obs_sd` must be a positive scalar or length-nobs vector.")
  }
  weights <- 1.0 / obs_sd_vec

  # Prior covariance diagonal -------------------------------------------
  if (is.null(parcov)) {
    parcov_diag <- apply(par_mat, 2L, stats::var)
    parcov_diag[parcov_diag <= 0 | !is.finite(parcov_diag)] <- 1.0
  } else {
    parcov_diag <- as.numeric(parcov)
    if (length(parcov_diag) != npar || any(parcov_diag <= 0)) {
      stop(
        sprintf(
          "`parcov` must be a positive length-%d vector.", npar
        ),
        call. = FALSE
      )
    }
  }
  parcov_inv <- 1.0 / parcov_diag

  # Lambda / ES-MDA inflation schedule -----------------------------------
  # Under `obs_perturbation = "mda"` the Marquardt damping and the MDA
  # inflation are the same number (alpha = lambda + 1, see
  # R/obs_perturbation.R), so the lambda schedule is *derived* from the alpha
  # schedule and the sum(1 / alpha) == 1 condition is enforced.
  if (obs_perturbation == "mda") {
    mda <- .mda_alpha_schedule(mda_alpha, lambda, lambda_supplied, noptmax)
    alpha_seq  <- mda$alpha
    lambda_seq <- mda$lambda
  } else {
    alpha_seq  <- rep(NA_real_, noptmax)
    lambda_seq <- .recycle_to(as.numeric(lambda), noptmax)
  }

  # Observation-noise stream --------------------------------------------
  # `seed` is recorded so the manifest can carry it; when it is NULL the
  # noise is drawn from the session stream and reproducibility is the
  # caller's own set.seed(), as for any other stochastic R function.
  noise_seed <- NA_integer_
  if (!is.null(seed)) {
    noise_seed <- .check_seed(seed)
    set.seed(noise_seed)
  }
  obs_noise_last <- NULL

  # Forward-model evaluation contract -----------------------------------
  # Accept a bare function, a typed pesto_forward_model, or a
  # multi-fidelity container. The schedule is only meaningful for the
  # latter; eval_at()/lvl_for() hide the dispatch from the loop below.
  is_mf <- S7::S7_inherits(forward_model, pesto_multifidelity_model)
  if (is_mf) {
    n_levels   <- length(forward_model@levels)
    fid_sched  <- .resolve_fidelity_schedule(fidelity_schedule,
                                             n_levels, noptmax)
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

  # IES iteration loop --------------------------------------------------
  par_prior_mean <- colMeans(par_mat)

  phi_history <- vector("list", noptmax)
  iter_meta   <- vector("list", noptmax)
  total_evals <- 0L
  total_failures <- 0L
  # Prior row numbers of the realisations still in the ensemble. One whose run
  # fails before an update leaves, because it cannot be a posterior draw.
  kept        <- seq_len(nreal)
  converged   <- FALSE
  n_iter_run  <- noptmax

  t0 <- proc.time()["elapsed"]

  obs_mat <- eval_at(par_mat, lvl_for(1L))
  total_evals    <- total_evals + nrow(par_mat)
  total_failures <- total_failures + attr(obs_mat, "n_failures")

  for (k in seq_len(noptmax)) {
    # A realisation is usable only if all its outputs are finite: this excludes
    # NA / NaN failures and any non-finite (Inf) outputs (srr G2.16).
    ok <- .finite_rows(obs_mat)
    if (!.enough_members(sum(ok), crossfit_folds)) {
      # Reliability gate: degenerate ensemble. Formerly a bare `stop()`;
      # now a typed abstention (P-08) carrying the same trigger condition
      # so the orchestra's refusal contract can see the decline.
      return(pesto_abstention(
        "degenerate_ensemble",
        detail = sprintf(
          "iteration %d: %d of %d realisations succeeded (%s).%s",
          k, sum(ok), length(ok),
          if (sum(ok) < 2L) "fewer than 2" else "too few to cross-fit",
          .failure_note(obs_mat)
        ),
        diagnostics = list(iteration = k, n_ok = sum(ok), nreal = nreal)
      ))
    }
    kept <- kept[ok]
    par_mat <- par_mat[ok, , drop = FALSE]
    obs_ok <- obs_mat[ok, , drop = FALSE]
    nreal_ok <- length(kept)

    # Shared GLM update core: forms anomalies/residuals, applies the (optional)
    # localised gain, the (optional) inflation, and the spread-ESS diagnostic.
    # The C++ kernels return the *negative-direction* step (Chen-Oliver 2013);
    # `.ies_apply_update()` applies it by subtraction so phi descends.
    folds <- .draw_folds(nreal_ok, crossfit_folds)
    # ES-MDA: a fresh N(0, alpha_k C_D) noise ensemble per assimilation
    # step, so realisation j assimilates d + sqrt(alpha_k) e_j rather than
    # the bare d every other realisation also sees.
    if (obs_perturbation == "mda") {
      obs_noise_last <- if (is.null(whiten)) {
        .draw_obs_noise(nobs, nreal_ok, obs_sd_vec, scale = alpha_seq[k])
      } else {
        crossprod(whiten, .draw_obs_noise(nobs, nreal_ok, rep(1, nobs),
                                          scale = alpha_seq[k]))
      }
      dimnames(obs_noise_last) <- list(obs_names_local, paste0("real_", kept))
    }

    step <- .ies_apply_update(
      par_ok       = par_mat,
      obs_ok       = t(.whiten(t(obs_ok), whiten)),
      obs_vec      = drop(.whiten(obs_vec, whiten)),
      weights      = if (is.null(whiten)) weights else rep(1, nobs),
      parcov_inv   = parcov_inv,
      prior_mean   = par_prior_mean,
      lambda       = lambda_seq[k],
      eigthresh    = eigthresh,
      use_approx   = use_approx,
      iter         = k,
      inflation    = inflation,
      localisation = localisation,
      obs_noise    = .whiten(obs_noise_last, whiten),
      folds        = folds
    )
    phi_vec <- step$phi
    phi_history[[k]] <- data.table::data.table(
      iteration   = k,
      realisation = kept,
      phi         = phi_vec
    )
    if (verbose) {
      message(sprintf(
        paste0("[pesto_ies_callback] iter %d/%d: phi mean=%.4g min=%.4g ",
               "max=%.4g (lambda=%.3g, nreal_ok=%d/%d, ess_ratio=%.3f)"),
        k, noptmax, mean(phi_vec), min(phi_vec), max(phi_vec),
        lambda_seq[k], nreal_ok, nreal, step$diag$spread_ess_ratio
      ))
    }

    par_mat[] <- step$par_ok_new

    iter_meta[[k]] <- c(
      list(
        lambda     = lambda_seq[k],
        mda_alpha  = alpha_seq[k],
        mean_phi   = mean(phi_vec),
        n_failures = sum(!ok)
      ),
      step$diag
    )

    # Optional convergence checker (the phi-reduction rule of White 2018). A
    # rise in phi is not convergence, so the run goes on.
    if (!is.null(phi_tol) && k > 1L) {
      prev_phi <- iter_meta[[k - 1L]]$mean_phi
      cur_phi  <- iter_meta[[k]]$mean_phi
      if (is.finite(prev_phi) && prev_phi > 0 && cur_phi <= prev_phi &&
          (prev_phi - cur_phi) / prev_phi < phi_tol) {
        converged  <- TRUE
        n_iter_run <- k
        if (obs_perturbation == "mda" && k < noptmax) {
          warning(
            sprintf(
              paste0("`phi_tol` stopped the run after %d of %d ES-MDA steps, ",
                     "so only sum(1 / alpha) = %.4g of one likelihood was ",
                     "assimilated. The posterior ensemble is correspondingly ",
                     "*under*-assimilated (too wide). Drop `phi_tol`, or ",
                     "supply an `mda_alpha` schedule whose first %d entries ",
                     "sum to 1 in reciprocal."),
              k, noptmax, sum(1 / alpha_seq[seq_len(k)]), k
            ),
            call. = FALSE
          )
        }
        break
      }
    }

    if (k < noptmax) {
      obs_mat <- eval_at(par_mat, lvl_for(k + 1L))
      total_evals    <- total_evals + nrow(par_mat)
      total_failures <- total_failures + attr(obs_mat, "n_failures")
    }
  }

  # Trim the per-iteration records to the number of iterations actually run
  # (a no-op unless the convergence checker stopped the run early).
  phi_history <- phi_history[seq_len(n_iter_run)]
  iter_meta   <- iter_meta[seq_len(n_iter_run)]

  # Final refresh and assemble result -----------------------------------
  # Always refresh at the highest fidelity so the returned ensemble is
  # at full resolution, regardless of the iteration schedule.
  obs_mat_final <- eval_at(par_mat, top_level)
  total_evals    <- total_evals + nrow(par_mat)
  total_failures <- total_failures + attr(obs_mat_final, "n_failures")

  runtime <- as.numeric(proc.time()["elapsed"] - t0)

  par_dt <- data.table::as.data.table(par_mat)
  data.table::setnames(par_dt, par_names_local)
  par_dt[, real_name := paste0("real_", kept)]
  data.table::setcolorder(par_dt, c("real_name", par_names_local))

  obs_dt <- data.table::as.data.table(obs_mat_final)
  data.table::setnames(obs_dt, obs_names_local)
  obs_dt[, real_name := paste0("real_", kept)]
  data.table::setcolorder(obs_dt, c("real_name", obs_names_local))

  # Fidelity provenance: a structured record for a multi-fidelity run
  # (so `as_manifest()` can close the C2 lineage), NULL for a plain
  # single-fidelity run (manifests stay byte-identical to before).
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
    iterations      = iter_meta,
    runtime_seconds = runtime,
    n_forward_evals = total_evals,
    failure_rate    = total_failures / total_evals,
    n_failures      = as.integer(total_failures),
    missed_update   = .missed_update(kept, nreal),
    converged       = converged,
    n_iterations    = n_iter_run,
    fidelity        = fidelity_record,
    # Assimilation inputs preserved so downstream code (e.g. A5
    # manifest emitter) can reconstruct the full run context.
    obs_target      = stats::setNames(obs_vec, obs_names_local),
    obs_sd          = stats::setNames(obs_sd_vec, obs_names_local),
    weights         = stats::setNames(weights, obs_names_local),
    # Assimilation-scheme provenance: which perturbation scheme ran, the
    # realised ES-MDA inflation schedule, the run seed (NA when the caller
    # relied on the session stream), and the noise ensemble of the final
    # assimilation step.
    obs_perturbation = c(
      list(
        scheme     = obs_perturbation,
        alpha      = alpha_seq[seq_len(n_iter_run)],
        seed       = noise_seed,
        obs_noise  = obs_noise_last
      ),
      if (!is.null(crossfit_folds)) list(crossfit_folds = crossfit_folds),
      if (!is.null(whiten)) list(obs_cov = obs_cov)
    )
  )
  class(output) <- c("pesto_ies_callback_result", "pesto_ies_result")
  output
}

#' Get PESTO package version information
#'
#' Returns the PESTO package version, plus the version of the PEST++ install
#' PESTO resolves (see [pestpp_available()] for how it is found). PESTO bundles
#' no binaries, so `pestpp_version` reports whatever install is configured, or
#' `"not found"` when there is none.
#'
#' @return A list with version strings: `pesto_version`, `pestpp_version`,
#'   `platform`, and `r_version`.
#' @examples
#' v <- pesto_version()
#' v$pesto_version
#' v$platform
#' @export
pesto_version <- function() {
  pkg_ver <- utils::packageVersion("PESTO")

  pestpp_ver <- tryCatch(
    .pestpp_binary_version(.find_pestpp_exe("pestpp-ies", NULL)),
    error = function(e) "not found"
  )

  list(
    pesto_version = as.character(pkg_ver),
    pestpp_version = pestpp_ver,
    platform = R.version$platform,
    r_version = R.version.string
  )
}


# Internal helpers ------------------------------------------------------

#' Validate the pre-coercion inputs to `pesto_ies_callback()`
#'
#' Catches the cheap, type-and-shape-level errors before the function
#' starts coercing the prior ensemble. Post-coercion checks (`nreal`,
#' `npar`, `nobs` agreement) stay inline in the caller, where the
#' derived shapes are visible.
#'
#' @noRd
#' @keywords internal
.check_pesto_ies_callback_inputs <- function(forward_model, noptmax,
                                             eigthresh) {
  ok_model <- is.function(forward_model) ||
    S7::S7_inherits(forward_model, pesto_forward_model) ||
    S7::S7_inherits(forward_model, pesto_multifidelity_model)
  if (!ok_model) {
    stop(
      paste0(
        "`forward_model` must be a function, a `pesto_forward_model`, ",
        "or a `pesto_multifidelity_model`."
      ),
      call. = FALSE
    )
  }
  if (length(noptmax) != 1L || !.is_count(noptmax)) {
    stop(
      "`noptmax` must be a positive integer scalar (>= 1).",
      call. = FALSE
    )
  }
  .check_eigthresh(eigthresh)
  invisible(TRUE)
}
