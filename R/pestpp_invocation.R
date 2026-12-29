# pestpp_invocation.R -- how PESTO hands control variables to a PEST++ binary.
#
# PEST++ takes NO control variables on the command line. Its parser accepts
#
#     <control_file> [/r|/j] [/e|/g|/h <host:port>]
#
# and nothing else; `/h` selects the PANTHER parallel run manager and its
# argument is a host:port, not a setting. Anything else is a fatal command-line
# error. Grounded 2026-07-15 against the authority -- usgs/pestpp,
# `src/libs/common/utilities.cpp`, `CmdLine::CmdLine` -- not against PESTO's
# own belief about PEST++, which is what got this wrong in the first place.
#
# Control variables therefore reach PEST++ only through the control file, and
# they live in two different places:
#
#   * `++key(value)` lines carry PestppOptions keys. The parser requires the
#     parentheses (`pest_utils::parse_plusplus_line` throws "incorrect format
#     for '++' line (missing'(')" without them), and rejects a duplicate key.
#     An unrecognised key is an error unless `forgive_unknown_args` is set.
#   * NOPTMAX is NOT a PestppOptions key. It belongs to `ControlInfo`
#     (`pest_data_structs.cpp`, `ControlInfo::assign_value_by_key`), which the
#     `++` path never falls back to, so `++noptmax(4)` is REJECTED. It sits in
#     `* control data`, line 7, field 1.
#
# The injection below edits lines in place, so the rest of the file stays as it
# is.


# NOPTMAX is field 1 of line 7 of `* control data`:
#   RSTFLE PESTMODE / NPAR NOBS ... / NTPLFLE NINSFLE ... / RLAMBDA1 ... /
#   RELPARMAX ... / PHIREDSWH ... / NOPTMAX PHIREDSTP ... / ICOV ICOR IEIG
.PESTO_NOPTMAX_LINE <- 7L


#' Assemble the `* model input/output` table
#'
#' PEST++ reads that section positionally: the first NTPLFLE lines are
#' template/model-input pairs and every line after them is an
#' instruction/model-output pair (`Pest.cpp`, `MODEL INPUT/OUTPUT`, which keys
#' off `i_tpl_ins < num_tpl_file`). So the two tables are bound by position and
#' templates must come first. Column names differ between them (`tpl`/`inp` vs
#' `ins`/`out`) and carry no meaning in the file, so they are bound by position
#' rather than by name.
#'
#' @param template_files data.table or `NULL`. Template/model-input pairs.
#' @param instruction_files data.table or `NULL`. Instruction/model-output
#'   pairs.
#'
#' @returns A two-column data.table, templates first.
#' @noRd
.pst_io_files <- function(template_files, instruction_files) {
  parts <- Filter(Negate(is.null), list(template_files, instruction_files))
  if (length(parts) == 0L) {
    return(data.table::data.table())
  }

  data.table::rbindlist(parts, use.names = FALSE)
}


#' Index of a control-file section header
#'
#' @param lines Character vector. The control file.
#' @param section Character. Section name without the leading `*`.
#'
#' @returns Integer index of the header line, or `NA_integer_` if absent.
#' @noRd
.pst_section_index <- function(lines, section) {
  hit <- grep(
    paste0("^[[:space:]]*\\*[[:space:]]*", section, "[[:space:]]*$"),
    lines,
    ignore.case = TRUE
  )
  if (length(hit) == 0L) NA_integer_ else hit[1L]
}


#' Data lines belonging to a control-file section
#'
#' Returns the indices of the lines after a section header and before the next
#' one. Blank lines, comments and `++` options are left out, as PEST++ does when
#' it counts lines.
#'
#' @param lines Character vector. The control file.
#' @param start Integer. Index of the section header.
#'
#' @returns Integer vector of line indices, in file order.
#' @noRd
.pst_section_lines <- function(lines, start) {
  if (is.na(start) || start >= length(lines)) {
    return(integer(0))
  }

  rest <- seq.int(start + 1L, length(lines))
  next_header <- rest[grepl("^[[:space:]]*\\*", lines[rest])]
  last <- if (length(next_header) > 0L) next_header[1L] - 1L else length(lines)
  if (last < start + 1L) {
    return(integer(0))
  }

  idx <- seq.int(start + 1L, last)
  idx[!grepl("^[[:space:]]*($|#|\\+\\+)", lines[idx])]
}


#' Set NOPTMAX in a control file's `* control data` section
#'
#' @param lines Character vector. The control file.
#' @param noptmax Integer. Iteration cap to write.
#'
#' @returns `lines`, with line 7 of `* control data` re-emitted.
#' @noRd
.pst_set_noptmax <- function(lines, noptmax) {
  start <- .pst_section_index(lines, "control data")
  if (is.na(start)) {
    stop(
      "control file has no `* control data` section, so `noptmax` cannot be ",
      "set.",
      call. = FALSE
    )
  }

  .pst_set_control(lines, .PESTO_NOPTMAX_LINE, 1L, as.integer(noptmax))
}


#' One `++` option per line
#'
#' PEST++ accepts several options on one line.
#'
#' @param lines Character vector. The control file.
#' @returns The `++` lines, split and without comments.
#' @noRd
.pst_split_plusplus <- function(lines) {
  lines <- trimws(sub("#.*$", "", lines[grepl("^[[:space:]]*\\+\\+", lines)]))
  lines <- unlist(strsplit(lines, "(?<=\\))[[:space:]+]+(?=[^[:space:]+])",
                           perl = TRUE))
  lines <- sub("^[+[:space:]]*", "++", lines)
  lines[lines != "++"]
}


#' Merge `++` options into a control file
#'
#' PEST++ refuses a duplicated key, so an option that the file already sets is
#' replaced.
#'
#' @param lines Character vector. The control file.
#' @param options Named list. PestppOptions keys and values.
#' @param drop Character vector. Keys to remove.
#'
#' @returns `lines`, with the requested options set.
#' @noRd
.pst_set_plusplus <- function(lines, options, drop = character()) {
  if (length(options) == 0L && length(drop) == 0L) {
    return(lines)
  }
  if (length(options) > 0L &&
      (is.null(names(options)) || any(!nzchar(names(options))))) {
    stop("every element of `extra_args` must be named.", call. = FALSE)
  }

  keys <- tolower(c(names(options), drop))
  kept <- lapply(lines, function(ln) {
    parts <- .pst_split_plusplus(ln)
    if (length(parts) == 0L) {
      return(ln)
    }
    hit <- tolower(trimws(sub("^\\+\\+([^(]*)\\(.*$", "\\1", parts))) %in% keys
    if (any(hit)) parts[!hit] else ln
  })

  emitted <- vapply(
    seq_along(options),
    function(i) {
      value <- options[[i]]
      if (length(value) != 1L) {
        stop(
          "`", names(options)[i], "` must be a single value; PEST++ reads a ",
          "`++` option as one `key(value)` pair.",
          call. = FALSE
        )
      }
      paste0("++", names(options)[i], "(", .pst_format(value), ")")
    },
    character(1)
  )

  c(unlist(kept), emitted)
}


#' Write the control file a PEST++ run will actually read
#'
#' Injects the caller's control variables into a copy of `pst_file` and writes
#' it beside the original, so relative template, instruction, and model-command
#' paths still resolve. The copy is left in place deliberately: it is the exact
#' input PEST++ was given, and the run's outputs are named after it.
#'
#' @param pst_file Character. Path to the user's control file.
#' @param working_dir Character. Directory to write the run file into.
#' @param noptmax Integer or `NULL`. `NULL` leaves the file's own value.
#' @param pestpp_options Named list. `++` options to set.
#'
#' @returns Character. Path to the control file to run -- `pst_file` itself when
#'   there is nothing to inject.
#' @noRd
.pesto_run_control_file <- function(pst_file,
                                    working_dir,
                                    noptmax = NULL,
                                    pestpp_options = list()) {
  # Nothing to change means nothing to write: run the caller's own file, so a
  # default call leaves no artefact behind and names its outputs after the file
  # the caller passed.
  if (is.null(noptmax) && length(pestpp_options) == 0L) {
    return(pst_file)
  }

  lines <- readLines(pst_file, warn = FALSE)

  # `* control data keyword` is the alternative to the positional section, and
  # PEST++ refuses to read a file that mixes it with `++` args. Both of this
  # function's injections would be wrong there, so refuse rather than write a
  # file the binary will reject for reasons the caller cannot see.
  if (.has_keyword_section(lines)) {
    stop(
      "control file uses `* control data keyword`, which PEST++ does not ",
      "allow alongside the `++` options PESTO sets. Convert it to the ",
      "positional `* control data` section, or set the options in the file ",
      "and leave PESTO's arguments at their defaults.",
      call. = FALSE
    )
  }

  if (!is.null(noptmax)) {
    lines <- .pst_set_noptmax(lines, noptmax)
  }
  lines <- .pst_set_plusplus(lines, pestpp_options)

  base <- tools::file_path_sans_ext(basename(pst_file))
  run_file <- file.path(working_dir, paste0(base, "_pesto.pst"))
  writeLines(lines, run_file)

  run_file
}


#' Control file for a pestpp-swp run
#'
#' pestpp-swp has several names for its input and output file options. When the
#' control file uses any of them, the run gets a copy that sets PESTO's names.
#'
#' @inheritParams .pesto_run_control_file
#' @returns Character. Path to the control file to run.
#' @noRd
.pesto_sweep_control_file <- function(pst_file, working_dir) {
  keys <- paste0("^[[:space:]]*\\+\\+[[:space:]]*(sweep_parameter_csv_file|",
                 "sweep_par_csv|sweep_parameter_file|sweep_output_csv_file|",
                 "sweep_obs_csv|sweep_output_file)[[:space:]]*\\(")
  lines <- readLines(pst_file, warn = FALSE)
  named <- grepl(keys, lines, ignore.case = TRUE)
  if (!any(named)) {
    return(pst_file)
  }
  run_file <- file.path(
    working_dir,
    paste0(tools::file_path_sans_ext(basename(pst_file)), "_pesto.pst")
  )
  writeLines(c(lines[!named], "++sweep_parameter_csv_file(sweep_in.csv)",
               "++sweep_output_csv_file(sweep_out.csv)"), run_file)
  run_file
}


#' Read the Sobol indices of a pestpp-sen run
#'
#' @param si_file,sti_file Paths of the first-order and total index files, or
#'   `NULL`.
#' @returns A data.table with columns `output`, `parameter_name`, `s_i` and
#'   `st_i`, or `NULL` when a file is missing.
#' @noRd
.read_sobol <- function(si_file, sti_file) {
  if (is.null(si_file) || is.null(sti_file)) {
    return(NULL)
  }
  long <- function(file, value) {
    data.table::melt(data.table::fread(file), id.vars = "output",
                     variable.name = "parameter_name", value.name = value,
                     variable.factor = FALSE)
  }
  merge(long(si_file, "s_i"), long(sti_file, "st_i"),
        by = c("output", "parameter_name"), sort = FALSE)
}


# Does a control file use the keyword form of the control data?
.has_keyword_section <- function(lines) {
  !is.na(.pst_section_index(lines, "control data keyword"))
}


# Is the use of observation noise settled by the caller or the control file? A
# file in keyword form counts as settled, because PESTO cannot add options to it.
.sets_noise <- function(pst_file, options) {
  if ("ies_no_noise" %in% tolower(names(options))) {
    return(TRUE)
  }
  lines <- readLines(pst_file, warn = FALSE)
  .has_keyword_section(lines) ||
    any(grepl("^\\+\\+ies_no_noise[[:space:]]*\\(", .pst_split_plusplus(lines),
              ignore.case = TRUE))
}


#' Read a PEST++ binary's version from its startup banner
#'
#' PEST++ has no `--version` flag. `pestpp-ies --version` is read as a *control
#' file name*: the binary prints its banner, fails on the missing
#' `--version.pst`, exits 1, and leaves `--version.log`, `--version.rec` and
#' `--version.rst` in the caller's working directory. Asking for the version
#' that way returned the whole failed run -- `std::exception` and all -- as the
#' version string, and looked right only because the banner is printed before
#' the error.
#'
#' Invoked with no arguments the binary prints the same banner, exits 1, and
#' writes nothing. That is the probe. Run from a temporary directory anyway, so
#' a future PEST++ that does emit files cannot litter the caller's.
#'
#' @param exe Character. Path to the binary.
#'
#' @returns Character. The version string, or `"unknown"` if the banner carries
#'   no `version:` line.
#' @noRd
.pestpp_binary_version <- function(exe) {
  probe_dir <- tempfile("pestpp_version_")
  dir.create(probe_dir)
  on.exit(unlink(probe_dir, recursive = TRUE), add = TRUE)

  old <- setwd(probe_dir)
  on.exit(setwd(old), add = TRUE, after = FALSE)

  # Exit status is 1 even on the clean banner path, so it carries no signal
  # here and is deliberately ignored; the banner is the answer.
  out <- suppressWarnings(system2(
    exe, args = character(0), stdout = TRUE, stderr = TRUE
  ))

  hit <- grep("^[[:space:]]*version:", out, value = TRUE)
  if (length(hit) == 0L) {
    return("unknown")
  }

  trimws(sub("^[[:space:]]*version:[[:space:]]*", "", hit[1L]))
}


#' Run a PEST++ binary on a control file
#'
#' Runs in `working_dir`, because the control file is passed by basename and
#' PEST++ resolves it -- and every relative path inside it -- against the
#' process's working directory.
#'
#' @param exe Character. Path to the binary.
#' @param pst_file Character. Control file to run; passed by basename.
#' @param working_dir Character. Directory to run in.
#' @param verbose Logical. Stream PEST++ output.
#'
#' @returns Integer exit code, in both the streaming and the capturing case.
#' @noRd
.pesto_run_pestpp <- function(exe, pst_file, working_dir, verbose = TRUE) {
  old <- setwd(working_dir)
  on.exit(setwd(old), add = TRUE)

  # The only argument PEST++ accepts here is the control file: no run-manager
  # switch (serial), and no control variables -- those are in the file.
  res <- suppressWarnings(system2(
    command = exe,
    args    = basename(pst_file),
    stdout  = if (verbose) "" else TRUE,
    stderr  = if (verbose) "" else TRUE,
    wait    = TRUE
  ))

  # system2() returns the exit code when output is streamed, but the captured
  # OUTPUT when it is not -- with the status hidden in an attribute that is
  # absent on success. Returning that verbatim put PEST++'s entire log in
  # `$exit_code` whenever `verbose = FALSE`, which is what the examples use.
  # Normalise here so callers get an exit code either way.
  if (is.character(res)) {
    status <- attr(res, "status")
    return(if (is.null(status)) 0L else as.integer(status))
  }

  as.integer(res)
}


#' List the output files of a PEST++ run
#'
#' @param working_dir Character. Directory PEST++ runs in.
#' @param base_name Character. Name of the control file, without extension.
#'
#' @returns A `file.info()` data frame of the files named `<base_name>.*`, with
#'   a `suffix` column holding what follows `base_name`.
#' @noRd
.run_outputs <- function(working_dir, base_name) {
  files <- list.files(working_dir)
  files <- files[startsWith(files, paste0(base_name, "."))]
  info <- file.info(file.path(working_dir, files), extra_cols = FALSE)
  info$suffix <- substring(files, nchar(base_name) + 1L)
  info
}


#' Paths of the files that are new or rewritten between two listings
#'
#' @param before,after Listings from `.run_outputs()`.
#'
#' @returns A list of paths, named by suffix.
#' @noRd
.written_since <- function(before, after) {
  old <- match(row.names(after), row.names(before))
  same <- !is.na(old) & after$mtime == before$mtime[old] &
    after$size == before$size[old]
  stats::setNames(as.list(row.names(after)[!same]), after$suffix[!same])
}


#' Path of the ensemble file with the highest iteration number
#'
#' @param written List from `.written_since()`.
#' @param kind Character. `"par"` or `"obs"`.
#'
#' @returns Character path, or `NULL` when the run wrote no such file.
#' @noRd
.last_iteration_file <- function(written, kind) {
  pattern <- paste0("^\\.([0-9]+)\\.", kind, "\\.(csv|jcb)$")
  hit <- written[grepl(pattern, names(written))]
  if (length(hit) == 0L) {
    return(NULL)
  }
  hit[[which.max(as.integer(sub(pattern, "\\1", names(hit))))]]
}


#' Read an ensemble file by its extension
#'
#' @param path Character path, or `NULL`.
#' @returns A data.table, or `NULL` for a `NULL` path.
#' @noRd
.read_ensemble_file <- function(path) {
  if (is.null(path)) {
    return(NULL)
  }
  if (tolower(tools::file_ext(path)) %in% c("jcb", "jco", "bin")) {
    return(.read_ensemble_binary(path))
  }
  data.table::fread(path)
}


#' Stop when a PEST++ binary reports failure
#'
#' @param exit_code Integer. Exit code of the run.
#' @param binary Character. Name of the binary, for the message.
#' @param working_dir,base_name As in `.run_outputs()`.
#'
#' @returns `TRUE`, invisibly, when the run succeeded. Otherwise raises an
#'   error of class `pesto_pestpp_error` with an `exit_code` field.
#' @noRd
.stop_if_pestpp_failed <- function(exit_code, binary, working_dir, base_name) {
  if (identical(as.integer(exit_code), 0L)) {
    return(invisible(TRUE))
  }
  stop(structure(
    class = c("pesto_pestpp_error", "error", "condition"),
    list(
      message = sprintf(
        paste0("%s failed with exit code %d, so there is no result to return. ",
               "Its record file, if it wrote one, is %s."),
        binary, as.integer(exit_code),
        file.path(working_dir, paste0(base_name, ".rec"))
      ),
      call = NULL,
      exit_code = as.integer(exit_code)
    )
  ))
}


#' Warn when pestpp-ies switched observation noise off by default
#'
#' pestpp-ies writes this decision to its record file, so the file is read
#' instead of repeating the rule here (`EnsembleMethodUtils.cpp`, 5.2.16).
#'
#' @param rec_file Character path of the record file, or `NULL`.
#'
#' @returns `TRUE`, invisibly.
#' @noRd
.warn_if_no_noise <- function(rec_file) {
  if (is.null(rec_file)) {
    return(invisible(TRUE))
  }
  rec <- readLines(rec_file, warn = FALSE)
  if (any(grepl("no obs-noise-specific options have been passed", rec,
                fixed = TRUE, useBytes = TRUE))) {
    warning(structure(
      class = c("pesto_no_noise_warning", "warning", "condition"),
      list(
        message = paste0(
          "pestpp-ies ran without observation noise, its default when the ",
          "control file sets no noise option. The ensemble is too narrow to ",
          "be read as uncertainty. Set `ies_no_noise` in the control file."
        ),
        call = NULL
      )
    ))
  }
  invisible(TRUE)
}
