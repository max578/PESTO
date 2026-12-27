#' Read an Ensemble File
#'
#' Reads an ensemble or a Jacobian that PEST or PEST++ wrote, as CSV or as a
#' binary file (`.jcb`, `.jco` or `.bin`).
#'
#' @param file Character. Path to the file.
#' @param format Character. `"csv"` (default) or `"binary"`.
#' @return A data.table with one row per realisation and one column per parameter
#'   or observation. The first column, `real_name`, holds the realisation names.
#'   For a Jacobian the rows are observations and `real_name` holds their names.
#' @examples
#' set.seed(1L)
#' ens <- data.table::data.table(
#'   real_name = sprintf("real_%02d", 1:10),
#'   k1 = rnorm(10, mean = 1.0, sd = 0.2),
#'   k2 = rnorm(10, mean = 0.5, sd = 0.1),
#'   k3 = rnorm(10, mean = 2.0, sd = 0.3)
#' )
#' tf <- tempfile(fileext = ".csv")
#' on.exit(unlink(tf), add = TRUE)
#' write_ensemble(ens, tf)
#' ens_back <- read_ensemble(tf, format = "csv")
#' identical(names(ens_back), names(ens))
#' nrow(ens_back) == nrow(ens)
#' @seealso [write_ensemble()]
#' @export
read_ensemble <- function(file, format = c("csv", "binary")) {
  format <- match.arg(format)
  .assert_path_exists(file, "file")

  if (format == "csv") {
    dt <- data.table::fread(file, header = TRUE)
    # First column is typically the realisation name
    if (ncol(dt) > 1 && is.character(dt[[1]])) {
      data.table::setnames(dt, 1, "real_name")
    }
    return(dt)
  } else {
    return(.read_ensemble_binary(file))
  }
}

#' Write an Ensemble File
#'
#' Writes an ensemble data.table to CSV format compatible with PEST++.
#'
#' @param ensemble A data.table with realisation data.
#' @param file Character. Output file path.
#' @param format Character. Only `"csv"` is supported; any other value is an
#'   error. Note the asymmetry with [read_ensemble()], which also reads PEST++
#'   binary: writing that format is not implemented.
#' @return Invisible `NULL`.
#' @examples
#' set.seed(1L)
#' ens <- data.table::data.table(
#'   real_name = sprintf("real_%02d", 1:5),
#'   k1 = runif(5, 0.1, 10),
#'   k2 = runif(5, 0.01, 1)
#' )
#' tf <- tempfile(fileext = ".csv")
#' on.exit(unlink(tf), add = TRUE)
#' write_ensemble(ens, tf)
#' file.exists(tf)
#' @seealso [read_ensemble()]
#' @export
write_ensemble <- function(ensemble, file, format = "csv") {
  # `csv` is the only implemented writer, so refuse anything else rather than
  # writing CSV under the name the caller asked for. `read_ensemble()` gates
  # its own `format` the same way.
  format <- match.arg(format, "csv")

  if (!data.table::is.data.table(ensemble)) {
    ensemble <- data.table::as.data.table(ensemble)
  }
  data.table::fwrite(ensemble, file)
  invisible(NULL)
}

#' Read a PEST++ binary matrix
#'
#' The three layouts of PEST++ 5.2.16 (`utilities.cpp`, `read_binary()` and
#' `read_dense_binary()`), told apart by the signs of the three header integers.
#' Names in the first layout are 12 characters for columns and 20 for rows, as
#' in PEST. They are 200 characters in the second. The third stores every
#' value, row by row, and gives the length of each name.
#'
#' @param file Path to a `.jco`, `.jcb` or `.bin` file.
#' @returns A data.table: `real_name` holds the row names, and the other columns
#'   carry the file's column names. The attribute `unnamed_columns` marks the
#'   columns that have a blank name in the file.
#' @noRd
.read_ensemble_binary <- function(file) {
  con <- file(file, "rb")
  on.exit(close(con))
  size <- file.size(file)

  bad <- function(why) {
    stop(sprintf("%s is not a PEST++ binary matrix: %s.", file, why),
         call. = FALSE)
  }
  int <- function(n) readBin(con, "integer", n, size = 4L, endian = "little")
  chars <- function(widths) {
    raw <- readBin(con, "raw", sum(widths))
    if (length(raw) < sum(widths)) bad("it ends too early")
    raw[raw == as.raw(0L)] <- charToRaw(" ")
    end <- cumsum(widths)
    trimws(vapply(seq_along(widths), function(i) {
      rawToChar(raw[seq.int(end[i] - widths[i] + 1, length.out = widths[i])])
    }, character(1L)))
  }

  head <- as.numeric(int(3L))
  if (length(head) < 3L || anyNA(head)) bad("it has no header")

  if (head[1L] == 0 && head[2L] < 0 && head[2L] == head[3L]) {
    # Dense ---------------------------------------------------------------
    n_col <- -head[2L]
    if (12 + 4 * n_col > size) bad("its header does not fit its size")
    col_names <- chars(int(n_col))
    rows <- list()
    row_names <- character()
    while (length(width <- int(1L)) == 1L) {
      if (is.na(width) || width < 0L || width > size) bad("a row name is damaged")
      row_names <- c(row_names, chars(width))
      values <- readBin(con, "double", n_col, size = 8L, endian = "little")
      if (length(values) < n_col) bad("it ends too early")
      rows[[length(rows) + 1L]] <- values
    }
    mat <- matrix(as.numeric(unlist(rows)), length(rows), n_col, byrow = TRUE)
  } else {
    # Row, column and value of each element, then the names ----------------
    long <- head[1L] > 0L
    n_col <- abs(head[1L])
    n_row <- abs(head[2L])
    nnz <- head[3L]
    index <- if (long) 8L else 4L
    width <- if (long) c(200L, 200L) else c(12L, 20L)
    expected <- 12 + nnz * (index + 8) + n_col * width[1L] + n_row * width[2L]
    if ((head[2L] > 0L) != long || n_col == 0L || n_row == 0L || nnz < 0L ||
        expected != size) {
      bad("its header does not fit its size")
    }

    body <- matrix(readBin(con, "raw", nnz * (index + 8)), index + 8)
    at <- readBin(as.vector(body[seq_len(index), ]), "integer",
                  nnz * index / 4L, size = 4L, endian = "little")
    if (long) {
      at <- matrix(at, 2L) + 1L
      row <- at[1L, ]
      col <- at[2L, ]
    } else {
      row <- (at - 1L) %% n_row + 1L
      col <- (at - 1L) %/% n_row + 1L
    }
    if (any(row < 1L | row > n_row | col < 1L | col > n_col)) {
      bad("an element lies outside the matrix")
    }
    mat <- matrix(0, n_row, n_col)
    mat[cbind(row, col)] <- readBin(as.vector(body[-seq_len(index), ]),
                                    "double", nnz, size = 8L, endian = "little")
    col_names <- chars(rep(width[1L], n_col))
    row_names <- chars(rep(width[2L], n_row))
  }

  blank <- !nzchar(col_names)
  col_names[blank] <- paste0("p", seq_len(n_col)[blank])

  dt <- data.table::as.data.table(mat)
  data.table::setnames(dt, col_names)
  dt <- cbind(data.table::data.table(real_name = row_names), dt)
  data.table::setattr(dt, "unnamed_columns", blank)
  dt
}
