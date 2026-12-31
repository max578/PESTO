test_that("create_pest_scenario produces valid pesto_pst", {
  pars <- data.table::data.table(
    parnme = c("k1", "k2", "ss1"),
    partrans = "log",
    parchglim = "factor",
    parval1 = c(1.0, 0.5, 0.001),
    parlbnd = c(0.01, 0.001, 1e-6),
    parubnd = c(100, 50, 0.1),
    pargp = c("hydraulic", "hydraulic", "storage")
  )
  obs <- data.table::data.table(
    obsnme = c("h1", "h2", "h3", "h4"),
    obsval = c(10.5, 12.3, 8.7, 15.1),
    weight = c(1, 1, 0.5, 1),
    obgnme = c("heads", "heads", "heads", "heads")
  )

  pst <- create_pest_scenario(
    parameters = pars,
    observations = obs,
    model_command = "python run_model.py"
  )

  expect_s3_class(pst, "pesto_pst")
  expect_equal(pst$control_data$npar, 3L)
  expect_equal(pst$control_data$nobs, 4L)
  expect_equal(pst$control_data$npargp, 2L)
  expect_equal(pst$control_data$nobsgp, 1L)
})

test_that("write_pst and read_pst roundtrip", {
  pars <- data.table::data.table(
    parnme = c("k1", "k2"),
    partrans = c("log", "log"),
    parchglim = c("factor", "factor"),
    parval1 = c(1.0, 0.123456789012),
    parlbnd = c(0.01, 0.001),
    parubnd = c(100, 50),
    pargp = c("hk", "hk"),
    scale = c(1.0, 1.0),
    offset = c(0.0, 0.0),
    dercom = c(1L, 1L)
  )
  obs <- data.table::data.table(
    obsnme = c("h1", "h2"),
    obsval = c(10.5, 12.3),
    weight = c(1.0, 1.0),
    obgnme = c("heads", "heads")
  )

  pst <- create_pest_scenario(pars, obs, "python model.py",
                               pestpp_options = list(
                                 ies_num_reals = 50,
                                 noptmax = 3
                               ))

  # Write and read back
  tmp <- tempfile(fileext = ".pst")
  on.exit(unlink(tmp))

  write_pst(pst, tmp)
  expect_true(file.exists(tmp))

  pst2 <- read_pst(tmp)
  expect_s3_class(pst2, "pesto_pst")
  expect_equal(pst2$control_data$npar, 2L)
  expect_equal(pst2$control_data$nobs, 2L)
  expect_equal(pst2$parameters, pst$parameters)
  expect_equal(pst2$observations, pst$observations)
  expect_equal(pst2$model_command, "python model.py")
  expect_null(pst2$io_files)

  # A section PESTO does not know ends the one before it.
  txt <- readLines(tmp)
  at <- which(txt == "* model command line")
  writeLines(append(txt, c("* derivatives command line", "run it all now"),
                    at - 1L), tmp)
  expect_equal(read_pst(tmp)$observations, pst$observations)
})

# A control file with sections, comments and values that a rewrite could lose.
.full_pst <- function() {
  path <- tempfile(fileext = ".pst")
  writeLines(c(
    "pcf", "# a comment", "* control data", "restart  regularisation",
    "  3 2 1 1 2", "1 1 single point 1 0 0", "10.0 3.0 0.25 0.02 7",
    "3.0 3.0 0.01", "0.2", "25 0.005 3 3 0.005 3", "0 0 0",
    "* singular value decomposition", "1", "2 1e-7", "0",
    "* parameter groups", "g relative 0.015 0.0 switch 2.0 parabolic",
    "* parameter data",
    "k1 log factor 1.23456789012345678 1.0d-4 1000 g 1.0 0.0 1",
    "k2 tied factor 2.5 0.0001 1000 g 1.0 0.0 1",
    "k3 fixed factor 1e-9 1e-12 1 g 1.0 0.0 1", "k2 k1",
    "* observation groups", "og", "regul",
    "* observation data", "h1 13.0 1.0 og", "h2 6.0 0.333333333333 og",
    "* model command line", "./model.sh  -x", "* model input/output",
    "model.tpl model.in", "model.ins model.out", "* prior information",
    "pi1 1.0 * log(k1) = 0.0 1.0 regul", "* regularisation",
    "1.0 1.05 0.1", "1.0 1e-10 1e10", "1.3 1e-2 1",
    "++ies_num_reals(30) ++ies_lambda_mults(0.1,1)"
  ), path)
  path
}

# Lines of the file that `write_pst()` makes of `pst`.
.written <- function(pst) {
  path <- tempfile(fileext = ".pst")
  write_pst(pst, path)
  readLines(path)
}

test_that("a control file that was read and not changed is written unchanged", {
  path <- .full_pst()
  expect_identical(.written(read_pst(path)), readLines(path))
})

test_that("read_pst() returns every part it documents", {
  pst <- read_pst(.full_pst())
  expect_identical(pst$parameters$parval1[1], 1.23456789012345678)
  expect_identical(pst$parameters$parlbnd, c(1e-4, 1e-4, 1e-12))
  expect_identical(as.list(pst$tied_parameters),
                   list(parnme = "k2", partied = "k1"))
  expect_identical(pst$parameter_groups$derinc, 0.015)
  expect_identical(pst$observation_groups$obgnme, c("og", "regul"))
  expect_identical(pst$prior_information, "pi1 1.0 * log(k1) = 0.0 1.0 regul")
  expect_identical(pst$control_data$noptmax, 25L)
  expect_identical(pst$pestpp_options,
                   list(ies_num_reals = 30, ies_lambda_mults = "0.1,1"))
})

test_that("write_pst() changes only what was changed", {
  path <- .full_pst()
  before <- readLines(path)
  pst <- read_pst(path)

  one <- pst
  one$observations$weight[1] <- 1 / 3
  after <- .written(one)
  # Platforms may write the last digits differently, so weights are compared as
  # numbers and the rest as text.
  changed <- do.call(rbind, strsplit(after[after != before], " +"))
  expect_identical(changed[, -3L], cbind(c("h1", "h2"), c("13", "6"), "og"))
  expect_equal(as.numeric(changed[, 3L]), c(1 / 3, 0.333333333333),
               tolerance = 1e-15)

  # A new observation changes the count too; tied parameters stay.
  two <- pst
  two$observations <- rbind(two$observations,
                            list(obsnme = "h3", obsval = 1, weight = 1,
                                 obgnme = "og"))
  two$parameters$parval1[3] <- 2e-9
  back <- read_pst({
    out <- tempfile()
    write_pst(two, out)
    out
  })
  expect_identical(back$control_data$nobs, 3L)
  expect_equal(back$observations, two$observations)
  # R can read a 17-digit number one unit off in the last place.
  expect_equal(back$parameters, two$parameters, tolerance = 1e-15)
  expect_equal(back$tied_parameters, pst$tied_parameters)

  three <- pst
  three$control_data$noptmax <- 4L
  three$pestpp_options$ies_num_reals <- NULL
  three$pestpp_options$ies_no_noise <- FALSE
  expect_identical(
    .written(three),
    c(sub("^25 0.005 3 3 0.005 3$", "4 0.005 3 3 0.005 3",
          utils::head(before, -1L)),
      "++ies_lambda_mults(0.1,1)", "++ies_no_noise(FALSE)")
  )
})

test_that("a section that points to another file is kept", {
  path <- .full_pst()
  lines <- sub("^\\* observation data$", "* observation data external",
               readLines(path))
  writeLines(lines, path)
  pst <- read_pst(path)
  expect_null(pst$observations)
  expect_identical(.written(pst), lines)
})
