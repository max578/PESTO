#' Read a PEST Control File (.pst)
#'
#' Reads a PEST or PEST++ control file. The parts listed below become tables or
#' vectors that you can change, and [write_pst()] writes a control file with the
#' changes and everything else as it was.
#'
#' Sections that point to other files (`* parameter data external` and similar)
#' and the `* control data keyword` section are kept but not parsed.
#'
#' @param file Character. Path to the .pst file.
#' @return A list of class `pesto_pst` containing:
#'   \describe{
#'     \item{control_data}{List of control variables: `rstfle`, `pestmode`, the
#'       counts `npar`, `nobs`, `npargp`, `nprior`, `nobsgp`, `ntplfle` and
#'       `ninsfle`, and `noptmax`}
#'     \item{parameter_groups}{data.table of parameter groups}
#'     \item{parameters}{data.table of parameters}
#'     \item{tied_parameters}{data.table of tied parameters (`parnme`) and the
#'       parameter each is tied to (`partied`)}
#'     \item{observation_groups}{data.table of observation groups}
#'     \item{observations}{data.table of observations}
#'     \item{model_command}{Character vector of model command lines}
#'     \item{io_files}{data.table of file pairs: template and model input files
#'       first, then instruction and model output files}
#'     \item{prior_information}{Character vector of prior information lines}
#'     \item{pestpp_options}{Named list of `++` options}
#'     \item{lines}{The file as it was read}
#'     \item{file}{Path of the file}
#'   }
#'   A part that the file does not have is `NULL`.
#' @examples
#' pars <- data.table::data.table(
#'   parnme = c("k1", "k2", "k3"),
#'   partrans = c("log", "log", "none"),
#'   parchglim = "factor",
#'   parval1 = c(1.0, 0.5, 0.1),
#'   parlbnd = c(0.01, 0.001, 0.0),
#'   parubnd = c(100, 50, 1.0),
#'   pargp = c("hydraulic", "hydraulic", "storage")
#' )
#' obs <- data.table::data.table(
#'   obsnme = c("h1", "h2", "h3"),
#'   obsval = c(1.0, 2.0, 1.5),
#'   weight = c(1.0, 1.0, 0.5),
#'   obgnme = "head"
#' )
#' pst <- create_pest_scenario(pars, obs, model_command = "echo run")
#' tf <- tempfile(fileext = ".pst")
#' on.exit(unlink(tf), add = TRUE)
#' write_pst(pst, tf)
#' pst_back <- read_pst(tf)
#' pst_back$control_data$npar
#' pst_back$control_data$nobs
#' @seealso [write_pst()], [create_pest_scenario()]
#' @export
read_pst <- function(file) {
  .assert_path_exists(file, "file")
  lines <- readLines(file, warn = FALSE)
  result <- .pst_parse(lines)
  result$lines <- lines
  result$file <- normalizePath(file, mustWork = FALSE)
  class(result) <- "pesto_pst"
  result
}

# Column names of the group and data sections, in file order.
.PST_COLS <- list(
  parameter_groups = c("pargpnme", "inctyp", "derinc", "derinclb", "forcen",
                       "derincmul", "dermthd"),
  parameters = c("parnme", "partrans", "parchglim", "parval1", "parlbnd",
                 "parubnd", "pargp", "scale", "offset", "dercom"),
  observation_groups = "obgnme",
  observations = c("obsnme", "obsval", "weight", "obgnme")
)

# Section headers of the parts that write_pst() can change.
.PST_SECTIONS <- c(
  parameter_groups =
    "(parameter groups|group definitions and derivative data)",
  parameters = "parameter data",
  observation_groups = "observation groups",
  observations = "observation data",
  model_command = "model command line",
  io_files = "model input/output",
  prior_information = "prior information"
)

# The parts of a control file that PESTO understands, as a plain list.
.pst_parse <- function(lines) {
  body <- function(section) {
    lines[.pst_section_lines(lines, .pst_section_index(lines, section))]
  }
  tokens <- function(section) {
    strsplit(trimws(sub("[[:space:]]#.*$", "", body(section))),
             "[[:space:]]+")
  }
  field <- function(rows, k, default = NA_character_) {
    vapply(rows, function(r) if (length(r) >= k) r[k] else default, "")
  }

  result <- list()

  cd <- tokens("control data")
  if (length(cd) > 0L) {
    get <- function(line, k) if (length(cd) < line) NA_character_ else cd[[line]][k]
    int <- function(line, k) suppressWarnings(as.integer(get(line, k)))
    result$control_data <- list(
      rstfle = get(1L, 1L), pestmode = get(1L, 2L),
      npar = int(2L, 1L), nobs = int(2L, 2L), npargp = int(2L, 3L),
      nprior = int(2L, 4L), nobsgp = int(2L, 5L),
      ntplfle = int(3L, 1L), ninsfle = int(3L, 2L),
      noptmax = int(.PESTO_NOPTMAX_LINE, 1L)
    )
  }

  rows <- tokens(.PST_SECTIONS[["parameter_groups"]])
  if (length(rows) > 0L) {
    # Two optional columns set PEST's split slope analysis.
    cols <- c(.PST_COLS$parameter_groups, "splitthresh", "splitreldiff",
              "splitaction")[seq_len(min(10L, max(7L, lengths(rows))))]
    groups <- lapply(seq_along(cols), function(k) field(rows, k))
    data.table::setDT(groups)
    data.table::setnames(groups, cols)
    for (col in intersect(c("derinc", "derinclb", "derincmul"), cols)) {
      data.table::set(groups, j = col, value = .pst_number(groups[[col]]))
    }
    result$parameter_groups <- groups
  }

  rows <- tokens("parameter data")
  tied <- rows[lengths(rows) == 2L]
  rows <- rows[lengths(rows) >= 7L]
  if (length(rows) > 0L) {
    result$parameters <- data.table::data.table(
      parnme = field(rows, 1L), partrans = field(rows, 2L),
      parchglim = field(rows, 3L), parval1 = .pst_number(field(rows, 4L)),
      parlbnd = .pst_number(field(rows, 5L)),
      parubnd = .pst_number(field(rows, 6L)), pargp = field(rows, 7L),
      scale = .pst_number(field(rows, 8L, "1")),
      offset = .pst_number(field(rows, 9L, "0")),
      dercom = as.integer(field(rows, 10L, "1"))
    )
  }
  if (length(tied) > 0L) {
    result$tied_parameters <- data.table::data.table(
      parnme = field(tied, 1L), partied = field(tied, 2L)
    )
  }

  rows <- tokens("observation groups")
  if (length(rows) > 0L) {
    result$observation_groups <- data.table::data.table(obgnme = field(rows, 1L))
    # A second column names a covariance matrix file.
    if (any(lengths(rows) > 1L)) {
      covfile <- field(rows, 2L)
      result$observation_groups[, covfile := covfile]
    }
  }

  rows <- tokens("observation data")
  rows <- rows[lengths(rows) >= 3L]
  if (length(rows) > 0L) {
    result$observations <- data.table::data.table(
      obsnme = field(rows, 1L), obsval = .pst_number(field(rows, 2L)),
      weight = .pst_number(field(rows, 3L)), obgnme = field(rows, 4L)
    )
  }

  command <- trimws(body("model command line"))
  if (length(command) > 0L) result$model_command <- command

  rows <- tokens("model input/output")
  rows <- rows[lengths(rows) >= 2L]
  if (length(rows) > 0L) {
    result$io_files <- data.table::data.table(
      template_file = field(rows, 1L), model_file = field(rows, 2L)
    )
  }

  prior <- trimws(body("prior information"))
  if (length(prior) > 0L) result$prior_information <- prior

  options <- .pst_split_plusplus(lines)
  options <- options[grepl("^\\+\\+[^#]", options)]
  if (length(options) > 0L) {
    value <- trimws(sub("^[^(]*\\((.*)\\).*$", "\\1", options))
    names(value) <- trimws(sub("^\\+\\+([^(]*)\\(.*$", "\\1", options))
    result$pestpp_options <- lapply(as.list(value), function(v) {
      number <- suppressWarnings(as.numeric(v))
      if (!is.na(number)) return(number)
      if (tolower(v) %in% c("true", "false")) return(tolower(v) == "true")
      v
    })
  }

  result
}

# Numbers as PEST reads them: Fortran also writes exponents with a D.
.pst_number <- function(x) as.numeric(sub("[dD]", "e", x))

# Text that reads back as the same number: 15 digits, or 17 where needed.
.pst_format <- function(x) {
  if (!is.numeric(x)) return(as.character(x))
  short <- sprintf("%.15g", x)
  same <- is.na(x) | as.numeric(short) == x
  ifelse(same, short, sprintf("%.17g", x))
}

.pst_rows <- function(table) {
  columns <- lapply(as.list(table), function(x) {
    x <- .pst_format(x)
    ifelse(is.na(x), "", x)
  })
  trimws(do.call(paste, unname(columns)))
}

#' Write a PEST Control File (.pst)
#'
#' Writes a `pesto_pst` object to a control file for PEST or PEST++.
#'
#' For an object from [read_pst()], the file is the one that was read, with only
#' your changes in it. Sections PESTO does not know, comments and layout stay as
#' they were, and an unchanged object gives an identical file. The tables
#' (`parameters`, `observations` and the group tables), `model_command`,
#' `io_files`, `prior_information`, `pestpp_options` and `control_data` can be
#' changed. The counts in the control data follow the tables, except `ntplfle`
#' and `ninsfle`, which say how many rows of `io_files` are of each kind.
#'
#' For an object from [create_pest_scenario()], control variables and derivative
#' settings that the object does not hold get common PEST values.
#'
#' @param pst A `pesto_pst` object, from [read_pst()] or
#'   [create_pest_scenario()].
#' @param file Character. Output file path.
#' @return Invisible `NULL`. File is written as a side effect.
#' @examples
#' pars <- data.table::data.table(
#'   parnme = c("k1", "k2"), partrans = "log", parchglim = "factor",
#'   parval1 = c(1.0, 0.5), parlbnd = c(0.01, 0.001),
#'   parubnd = c(100, 50), pargp = "hydraulic"
#' )
#' obs <- data.table::data.table(
#'   obsnme = c("h1", "h2"), obsval = c(1.0, 2.0),
#'   weight = c(1.0, 1.0), obgnme = "head"
#' )
#' pst <- create_pest_scenario(pars, obs, model_command = "echo run")
#' tf <- tempfile(fileext = ".pst")
#' on.exit(unlink(tf), add = TRUE)
#' write_pst(pst, tf)
#' file.exists(tf)
#' @seealso [read_pst()]
#' @export
write_pst <- function(pst, file) {
  if (!inherits(pst, "pesto_pst")) {
    stop("`pst` must be a `pesto_pst` object.", call. = FALSE)
  }
  .assert_character_scalar(file, "file")

  lines <- if (is.null(pst$lines)) .pst_skeleton(pst) else pst$lines
  writeLines(.pst_update(lines, pst), file)
  invisible(NULL)
}

# A control file with every section of an object that was not read from a file.
.pst_skeleton <- function(pst) {
  cd <- pst$control_data
  par_groups <- pst$parameter_groups %||%
    .pst_default_groups(pst$parameters$pargp)
  obs_groups <- pst$observation_groups %||%
    data.table::data.table(obgnme = unique(pst$observations$obgnme))
  c(
    "pcf",
    "* control data",
    paste(cd$rstfle, cd$pestmode),
    paste(cd$npar, cd$nobs, cd$npargp, cd$nprior, cd$nobsgp),
    paste(cd$ntplfle, cd$ninsfle, "double point 1 0 0"),
    "10.0 2.0 0.3 0.03 10",
    "10.0 10.0 0.001",
    "0.1",
    paste(as.integer(cd$noptmax %||% 30L), "0.005 4 4 0.005 4"),
    "1 1 1",
    "* parameter groups", .pst_rows(par_groups),
    "* parameter data", .pst_rows(pst$parameters),
    "* observation groups", .pst_rows(obs_groups),
    "* observation data", .pst_rows(pst$observations),
    "* model command line", pst$model_command,
    "* model input/output",
    if (NROW(pst$io_files) > 0L) .pst_rows(pst$io_files)
  )
}

# Derivative settings that PEST's manual suggests as a starting point.
.pst_default_groups <- function(names) {
  data.table::data.table(
    pargpnme = setdiff(unique(names), "none"), inctyp = "relative",
    derinc = 0.01, derinclb = 0, forcen = "switch", derincmul = 2,
    dermthd = "parabolic"
  )
}

# Bring the lines of a control file up to date with a `pesto_pst` object. A
# section is written again only when its content differs from the lines.
.pst_update <- function(lines, pst) {
  old <- .pst_parse(lines)
  changed <- function(part) {
    !isTRUE(all.equal(old[[part]], pst[[part]], tolerance = 0,
                      check.attributes = FALSE))
  }
  rows_of <- function(part) {
    x <- pst[[part]]
    if (is.data.frame(x)) .pst_rows(x) else as.character(x)
  }

  for (part in names(.PST_SECTIONS)) {
    # A part the object lacks is left alone, so `$<- NULL` deletes nothing.
    if (is.null(pst[[part]]) || NROW(pst[[part]]) == 0L) next
    if (!changed(part) &&
        !(part == "parameters" && changed("tied_parameters"))) next
    if (part == "parameters") {
      new <- c(rows_of(part), if (!is.null(pst$tied_parameters)) {
        .pst_rows(pst$tied_parameters)
      })
    } else {
      new <- rows_of(part)
    }
    lines <- .pst_replace_section(lines, .PST_SECTIONS[[part]], new, part)
  }

  # Control data -----------------------------------------------------------
  cd <- pst$control_data
  if (!is.null(cd) && !is.null(old$control_data)) {
    sizes <- list(npar = NROW(pst$parameters), nobs = NROW(pst$observations),
                  npargp = NROW(pst$parameter_groups),
                  nobsgp = NROW(pst$observation_groups),
                  # A line that starts with & continues the one before it.
                  nprior = sum(!startsWith(as.character(pst$prior_information),
                                           "&")))
    for (nm in names(sizes)) {
      if (sizes[[nm]] > 0L) cd[[nm]] <- sizes[[nm]]
    }
    at <- list(rstfle = c(1L, 1L), pestmode = c(1L, 2L), npar = c(2L, 1L),
               nobs = c(2L, 2L), npargp = c(2L, 3L), nprior = c(2L, 4L),
               nobsgp = c(2L, 5L), ntplfle = c(3L, 1L), ninsfle = c(3L, 2L),
               noptmax = c(.PESTO_NOPTMAX_LINE, 1L))
    for (nm in intersect(names(at), names(cd))) {
      value <- cd[[nm]]
      if (is.null(value) || is.na(value) ||
          isTRUE(value == old$control_data[[nm]])) next
      lines <- .pst_set_control(lines, at[[nm]][1L], at[[nm]][2L], value)
    }
  }

  # PEST++ options ---------------------------------------------------------
  new <- pst$pestpp_options
  gone <- setdiff(names(old$pestpp_options), names(new))
  same <- vapply(names(new), function(nm) {
    identical(old$pestpp_options[[nm]], new[[nm]])
  }, logical(1L))
  .pst_set_plusplus(lines, new[!same], drop = gone)
}

# Replace the data lines of a section, or add the section before the options.
.pst_replace_section <- function(lines, section, new, part) {
  start <- .pst_section_index(lines, section)
  if (is.na(start)) {
    option <- grep("^[[:space:]]*\\+\\+", lines)
    after <- if (length(option) > 0L) option[1L] - 1L else length(lines)
    return(append(lines, c(paste("*", .pst_section_title(part)), new), after))
  }
  idx <- .pst_section_lines(lines, start)
  if (length(idx) > 0L) lines <- lines[-idx]
  append(lines, new, start)
}

.pst_section_title <- function(part) {
  if (part == "parameter_groups") "parameter groups" else .PST_SECTIONS[[part]]
}

# Set one value of the control data section and keep the rest of its line.
.pst_set_control <- function(lines, line, k, value) {
  idx <- .pst_section_lines(lines, .pst_section_index(lines, "control data"))
  if (length(idx) < line) {
    stop(sprintf(paste0("`* control data` has %d lines, so line %d cannot be ",
                        "set. PEST++ does not accept this control file."),
                 length(idx), line), call. = FALSE)
  }
  tokens <- strsplit(trimws(lines[idx[line]]), "[[:space:]]+")[[1L]]
  tokens[k] <- .pst_format(value)
  lines[idx[line]] <- paste(tokens, collapse = " ")
  lines
}

#' Print method for pesto_pst objects
#' @param x A `pesto_pst` object.
#' @param ... Ignored.
#' @return Invisibly returns `x`. Called for the side effect of printing.
#' @examples
#' pars <- data.table::data.table(
#'   parnme = c("k1", "k2"), partrans = "log", parchglim = "factor",
#'   parval1 = c(1.0, 0.5), parlbnd = c(0.01, 0.001),
#'   parubnd = c(100, 50), pargp = "hydraulic"
#' )
#' obs <- data.table::data.table(
#'   obsnme = c("h1", "h2"), obsval = c(1.0, 2.0),
#'   weight = c(1.0, 1.0), obgnme = "head"
#' )
#' pst <- create_pest_scenario(pars, obs, model_command = "echo run")
#' print(pst)
#' @export
print.pesto_pst <- function(x, ...) {
  cat("PESTO PST Control File\n")
  cat("---------------------\n")
  if (!is.null(x$control_data)) {
    cat(sprintf("Parameters:   %d\n", x$control_data$npar))
    cat(sprintf("Observations: %d\n", x$control_data$nobs))
    cat(sprintf("Par groups:   %d\n", x$control_data$npargp))
    cat(sprintf("Obs groups:   %d\n", x$control_data$nobsgp))
  }
  if (!is.null(x$pestpp_options)) {
    cat(sprintf("PEST++ options: %d\n", length(x$pestpp_options)))
  }
  cat(sprintf("Source: %s\n", x$file))
  invisible(x)
}
