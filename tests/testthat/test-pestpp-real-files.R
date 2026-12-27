# test-pestpp-real-files.R -- files exchanged with real PEST++ and PEST
# programs. Needs PESTPP_BIN or the programs on the PATH, as in
# test-pestpp-real-binary.R. The PESTCHEK test needs PEST_BIN.

skip_on_cran()

test_that("PESTCHEK finds no error in a control file from write_pst()", {
  exe <- file.path(Sys.getenv("PEST_BIN"), "pestchek")
  skip_if(!nzchar(Sys.getenv("PEST_BIN")) || !file.exists(exe),
          "PEST_BIN does not lead to pestchek")
  check <- function(pst_file) {
    old <- setwd(dirname(pst_file))
    on.exit(setwd(old))
    paste(suppressWarnings(system2(exe, sub("\\.pst$", "", basename(pst_file)),
                                   stdout = TRUE, stderr = TRUE)),
          collapse = "\n")
  }

  pst_file <- .real_problem(.real_dir("pestchek"))
  expect_match(check(pst_file), "No errors encountered")

  # The same file with edited tables and an added group.
  pst <- read_pst(pst_file)
  pst$parameters$parval1 <- c(1 / 3, 2e-7)
  pst$parameters$pargp[2] <- "g2"
  pst$parameter_groups <- pst$parameter_groups[c(1, 1)]
  pst$parameter_groups$pargpnme[2] <- "g2"
  write_pst(pst, pst_file)
  expect_match(check(pst_file), "No errors encountered")

  # PESTCHEK reports an error when there is one.
  pst$parameters$pargp[2] <- "missing"
  write_pst(pst, pst_file)
  expect_no_match(check(pst_file), "No errors encountered")
})

skip_if(!nzchar(.pestpp_exe("pestpp-ies")), "no PEST++ programs")

test_that("pesto_sensitivity('sobol') returns both indices", {
  pst_file <- .real_problem(.real_dir("sobol_table"))
  res <- pesto_sensitivity(pst_file, method = "sobol",
                           exe = .pestpp_exe("pestpp-sen"), verbose = FALSE)
  s <- res$sensitivity
  expect_named(s, c("output", "parameter_name", "s_i", "st_i"))
  expect_setequal(paste(s$output, s$parameter_name),
                  outer(c("phi", "h1", "h2"), c("k1", "k2"), paste))

  # The values are those of the files, cell by cell.
  si <- data.table::fread(file.path(dirname(pst_file), "m_pesto.sobol.si.csv"))
  at <- s$output == "h1" & s$parameter_name == "k2"
  expect_identical(s$s_i[at], si$k2[si$output == "h1"])
})

test_that("pesto_ies() returns the ensembles of a binary run", {
  run <- function(tag, binary) {
    pesto_ies(.real_problem(.real_dir(tag)), exe = .pestpp_exe("pestpp-ies"),
              num_reals = 6L, noptmax = 1L, verbose = FALSE,
              extra_args = list(ies_no_noise = "false",
                                ies_save_binary = binary))
  }
  bin <- run("jcb", "true")
  csv <- run("csv", "false")
  for (x in c("par_ensemble", "obs_ensemble")) {
    b <- bin[[x]][match(csv[[x]]$real_name, bin[[x]]$real_name)]
    expect_equal(as.data.frame(b), as.data.frame(csv[[x]]), tolerance = 1e-4,
                 ignore_attr = TRUE)
  }
})

test_that("pesto_sweep() runs the ensemble it is given", {
  ens <- data.table::data.table(real_name = c("a", "b", "c"),
                                k1 = c(5, 4, 3), k2 = c(1, 2, 3))
  check <- function(res, k1, k2) {
    # The model prints six decimals.
    expect_equal(res$results$h1, 2 * k1 + 3 * k2, tolerance = 1e-6)
    expect_equal(res$results$h2, k1 + k2, tolerance = 1e-6)
  }
  sweep <- function(pst_file, par) {
    pesto_sweep(pst_file, par, exe = .pestpp_exe("pestpp-swp"), verbose = FALSE)
  }

  pst_file <- .real_problem(.real_dir("sweep"))
  check(sweep(pst_file, ens), ens$k1, ens$k2)

  # A path is read, not the sweep_in.csv of the run above.
  path <- tempfile(fileext = ".csv")
  data.table::fwrite(ens[3:2], path)
  check(sweep(pst_file, path), c(3, 4), c(3, 2))

  # File names in the control file do not redirect the run.
  cat("++sweep_parameter_file(other.csv)\n++sweep_output_file(other.bin)\n",
      file = pst_file, append = TRUE)
  check(sweep(pst_file, ens), ens$k1, ens$k2)

  # A binary ensemble from pestpp-ies.
  ies_file <- .real_problem(.real_dir("sweep_jcb"))
  ies <- pesto_ies(ies_file, exe = .pestpp_exe("pestpp-ies"), num_reals = 4L,
                   noptmax = 1L, verbose = FALSE,
                   extra_args = list(ies_no_noise = "false",
                                     ies_save_binary = "true"))
  jcb <- file.path(dirname(ies_file), "m_pesto.1.par.jcb")
  check(sweep(pst_file, jcb), ies$par_ensemble$k1, ies$par_ensemble$k2)
})
