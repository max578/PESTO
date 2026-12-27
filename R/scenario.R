#' Create a PEST Scenario Programmatically
#'
#' Builds a `pesto_pst` object from R data structures, without
#' requiring an existing .pst file.
#'
#' @param parameters data.table. Parameter definitions with columns:
#'   `parnme`, `partrans`, `parchglim`, `parval1`, `parlbnd`, `parubnd`, `pargp`.
#' @param observations data.table. Observation definitions with columns:
#'   `obsnme`, `obsval`, `weight`, `obgnme`.
#' @param model_command Character. Model command line(s).
#' @param template_files data.table. Template/model input file pairs
#'   with columns `template_file`, `model_file`.
#' @param instruction_files data.table. Instruction/model output file pairs
#'   with columns `instruction_file`, `model_file`.
#' @param pestpp_options Named list. PEST++ options.
#' @return A `pesto_pst` object. Its `parameter_groups` table holds common
#'   derivative settings, which you can change.
#' @examples
#' pars <- data.table::data.table(
#'   parnme = c("k1", "k2"),
#'   partrans = "log",
#'   parchglim = "factor",
#'   parval1 = c(1.0, 0.5),
#'   parlbnd = c(0.01, 0.001),
#'   parubnd = c(100, 50),
#'   pargp = "hydraulic"
#' )
#' obs <- data.table::data.table(
#'   obsnme = c("h1", "h2"),
#'   obsval = c(1.0, 2.0),
#'   weight = c(1.0, 1.0),
#'   obgnme = "head"
#' )
#' pst <- create_pest_scenario(
#'   parameters    = pars,
#'   observations  = obs,
#'   model_command = "python model.py"
#' )
#' inherits(pst, "pesto_pst")
#' pst$control_data$npar
#' @export
create_pest_scenario <- function(parameters,
                                 observations,
                                 model_command,
                                 template_files = NULL,
                                 instruction_files = NULL,
                                 pestpp_options = list()) {
  # Coerce inputs to data.table without mutating the caller's copy ------
  if (!data.table::is.data.table(parameters)) {
    parameters <- data.table::as.data.table(parameters)
  } else {
    parameters <- data.table::copy(parameters)
  }
  if (!data.table::is.data.table(observations)) {
    observations <- data.table::as.data.table(observations)
  } else {
    observations <- data.table::copy(observations)
  }

  # Validate required columns -------------------------------------------
  .assert_required_cols(
    parameters,
    c(
      "parnme", "partrans", "parchglim", "parval1",
      "parlbnd", "parubnd", "pargp"
    ),
    "parameters"
  )
  .assert_required_cols(
    observations,
    c("obsnme", "obsval", "weight", "obgnme"),
    "observations"
  )

  # Fill in optional columns with PEST defaults -------------------------
  if (!"scale" %in% names(parameters)) parameters[, scale := 1.0]
  if (!"offset" %in% names(parameters)) parameters[, offset := 0.0]
  if (!"dercom" %in% names(parameters)) parameters[, dercom := 1L]

  npar <- nrow(parameters)
  nobs <- nrow(observations)
  parameter_groups <- .pst_default_groups(parameters$pargp)
  observation_groups <- data.table::data.table(
    obgnme = unique(observations$obgnme)
  )
  npargp <- nrow(parameter_groups)
  nobsgp <- nrow(observation_groups)
  ntpl <- if (!is.null(template_files)) nrow(template_files) else 0L
  nins <- if (!is.null(instruction_files)) nrow(instruction_files) else 0L

  pst <- list(
    control_data = list(
      rstfle   = "restart",
      pestmode = "estimation",
      npar     = npar,
      nobs     = nobs,
      npargp   = npargp,
      nprior   = 0L,
      nobsgp   = nobsgp,
      ntplfle  = ntpl,
      ninsfle  = nins
    ),
    parameter_groups = parameter_groups,
    parameters = parameters,
    observation_groups = observation_groups,
    observations = observations,
    model_command = model_command,
    io_files = .pst_io_files(template_files, instruction_files),
    pestpp_options = pestpp_options,
    file = NA_character_
  )

  class(pst) <- "pesto_pst"
  pst
}
