# test-pestpp-run-files.R -- pesto_ies() returns the last iteration of this
# run, and stops when there is no such result. A shell script stands in for
# pestpp-ies, so the files on disk are known exactly.

skip_on_os("windows")

.stub_run <- function(body, files = character()) {
  wd <- tempfile("stub_")
  dir.create(wd)
  pst <- create_pest_scenario(
    data.table::data.table(
      parnme = "k1", partrans = "none", parchglim = "factor", parval1 = 1,
      parlbnd = 0.1, parubnd = 10, pargp = "g"
    ),
    data.table::data.table(obsnme = "h1", obsval = 1, weight = 1,
                           obgnme = "head"),
    model_command = "true"
  )
  write_pst(pst, file.path(wd, "m.pst"))
  for (f in names(files)) writeLines(files[[f]], file.path(wd, f))
  exe <- file.path(wd, "stub")
  writeLines(c("#!/bin/sh", "c=$(basename \"$1\" .pst)", body), exe)
  Sys.chmod(exe, "0755")
  list(wd = wd, pst = file.path(wd, "m.pst"), exe = exe)
}

# Writes iterations 0 to `n`, each holding its own iteration number.
.stub_iterations <- function(n) {
  c("i=0",
    sprintf("while [ $i -le %d ]; do", n),
    "  printf 'real_name,k1\\n0,%s\\n' $i > \"$c.$i.par.csv\"",
    "  printf 'real_name,h1\\n0,%s\\n' $i > \"$c.$i.obs.csv\"",
    "  i=$((i+1))",
    "done")
}

test_that("the last iteration is chosen by number when ten or more exist", {
  s <- .stub_run(.stub_iterations(11L))
  res <- pesto_ies(s$pst, exe = s$exe, verbose = FALSE)

  expect_equal(res$par_ensemble$k1, 11)
  expect_equal(res$obs_ensemble$h1, 11)
})

test_that("a failed run is an error, and never returns an earlier result", {
  s <- .stub_run(.stub_iterations(3L))
  pesto_ies(s$pst, exe = s$exe, verbose = FALSE)
  writeLines(c("#!/bin/sh", "exit 1"), s$exe)

  err <- expect_error(pesto_ies(s$pst, exe = s$exe, verbose = FALSE),
                      class = "pesto_pestpp_error")
  expect_equal(err$exit_code, 1L)
})

test_that("files left by an earlier, longer run are not read", {
  s <- .stub_run(.stub_iterations(4L))
  pesto_ies(s$pst, exe = s$exe, verbose = FALSE)
  writeLines(c("#!/bin/sh", "c=$(basename \"$1\" .pst)",
               .stub_iterations(2L)), s$exe)
  res <- pesto_ies(s$pst, exe = s$exe, verbose = FALSE)

  expect_equal(res$par_ensemble$k1, 2)
  expect_true(file.exists(file.path(s$wd, "m_pesto.4.par.csv")))
})

test_that("a run that writes no ensemble returns none", {
  s <- .stub_run(
    "exit 0",
    files = list(m_pesto.7.par.csv = c("real_name,k1", "0,7"),
                 m_pesto.phi.actual.csv = c("iteration,mean", "0,99"))
  )
  res <- pesto_ies(s$pst, exe = s$exe, num_reals = 5, verbose = FALSE)

  expect_null(res$par_ensemble)
  expect_null(res$phi)
})

test_that("a control file whose name ends the same way is not mixed in", {
  s <- .stub_run(c(.stub_iterations(1L),
                   "printf 'real_name,k1\\n0,99\\n' > \"other$c.9.par.csv\""))
  res <- pesto_ies(s$pst, exe = s$exe, verbose = FALSE)

  expect_equal(res$par_ensemble$k1, 1)
})

test_that("the control file's own options hold unless an argument is given", {
  s <- .stub_run("cp \"$1\" seen.pst")
  write(c("++ies_num_reals(20)", "++ies_lambda_mults(1.0)"), s$pst,
        append = TRUE)
  seen <- function() readLines(file.path(s$wd, "seen.pst"))

  pesto_ies(s$pst, exe = s$exe, verbose = FALSE)
  expect_true(all(c("++ies_num_reals(20)", "++ies_lambda_mults(1.0)") %in%
                    seen()))

  pesto_ies(s$pst, exe = s$exe, num_reals = 7, lambda_scale_fac = c(0.1, 1),
            verbose = FALSE)
  expect_true(all(c("++ies_num_reals(7)", "++ies_lambda_mults(0.1,1)") %in%
                    seen()))
  expect_false("++ies_num_reals(20)" %in% seen())
})

test_that("a run pestpp-ies made without observation noise gives a warning", {
  # The line is the one pestpp-ies 5.2.16 writes to its record file.
  note <- paste0("  ---  NOTE: no obs-noise-specific options have been passed, ",
                 "resetting to `ies_no_noise` to true  ---  ")
  quiet <- .stub_run(.stub_iterations(1L))
  noted <- .stub_run(c(.stub_iterations(1L), "cp note.txt \"$c.rec\""),
                     files = list(note.txt = note))

  expect_warning(pesto_ies(noted$pst, exe = noted$exe, verbose = FALSE),
                 class = "pesto_no_noise_warning")
  expect_no_warning(pesto_ies(quiet$pst, exe = quiet$exe, verbose = FALSE))
})

test_that("pesto_ies() asks for observation noise unless it is settled", {
  noise <- function(option = NULL, ...) {
    s <- .stub_run("cp \"$1\" seen.pst")
    write(option, s$pst, append = TRUE)
    pesto_ies(s$pst, exe = s$exe, verbose = FALSE, ...)
    grep("no_noise", readLines(file.path(s$wd, "seen.pst")), value = TRUE,
         ignore.case = TRUE)
  }
  expect_identical(noise(character()), "++ies_no_noise(false)")
  expect_identical(noise("++IES_No_Noise(true)"), "++IES_No_Noise(true)")
  expect_identical(noise(character(), extra_args = list(ies_no_noise = "true")),
                   "++ies_no_noise(true)")
})

test_that("pesto_sweep() replaces sweep file names of the control file", {
  s <- .stub_run("cp \"$1\" seen.pst")
  write("++sweep_output_file(other.bin)", s$pst, append = TRUE)
  pesto_sweep(s$pst, data.frame(real_name = "a", k1 = 1), exe = s$exe,
              verbose = FALSE)
  seen <- readLines(file.path(s$wd, "seen.pst"))
  expect_true("++sweep_output_csv_file(sweep_out.csv)" %in% seen)
  expect_false(any(grepl("other", seen)))
})

test_that("a control file in keyword form runs as it is", {
  s <- .stub_run("cp \"$1\" seen.pst")
  lines <- c("pcf version=2", "* control data keyword", "noptmax 2")
  writeLines(lines, s$pst)
  pesto_ies(s$pst, exe = s$exe, verbose = FALSE)
  expect_identical(readLines(file.path(s$wd, "seen.pst")), lines)
})

.run_wrapper <- list(
  glm = function(s, ...) pesto_glm(s$pst, exe = s$exe, verbose = FALSE, ...),
  swp = function(s, par_ensemble = data.frame(real_name = "a", k1 = 1)) {
    pesto_sweep(s$pst, par_ensemble, exe = s$exe, verbose = FALSE)
  },
  sen = function(s, ...) {
    pesto_sensitivity(s$pst, exe = s$exe, verbose = FALSE, ...)
  }
)

test_that("every wrapper stops when its binary fails", {
  s <- .stub_run("exit 3")
  for (run in .run_wrapper) {
    err <- expect_error(run(s), class = "pesto_pestpp_error")
    expect_equal(err$exit_code, 3L)
  }
})

test_that("no wrapper returns files of an earlier run", {
  s <- .stub_run("exit 0", files = list(
    m.iobj = c("iteration,total", "0,1"), m.rei = "x", m.jco = "x",
    sweep_out.csv = c("run_id,h1", "0,99"),
    m_pesto.msn = c("parameter_name,sen_mean", "k1,99")
  ))
  expect_named(.run_wrapper$glm(s), c("exit_code", "runtime_seconds"))
  expect_null(.run_wrapper$swp(s)$results)
  expect_null(.run_wrapper$sen(s)$sensitivity)
})

test_that("a sweep reads the file it is given", {
  s <- .stub_run("cp sweep_in.csv sweep_out.csv")
  mine <- tempfile(fileext = ".csv")
  on.exit(unlink(mine))
  writeLines(c("real_name,k1", "a,42"), mine)
  writeLines(c("real_name,k1", "a,7"), file.path(s$wd, "sweep_in.csv"))

  expect_equal(.run_wrapper$swp(s, mine)$results$k1, 42)
  own <- file.path(s$wd, "sweep_in.csv")
  expect_equal(.run_wrapper$swp(s, own)$results$k1, 42)
  expect_error(.run_wrapper$swp(s, "absent.csv"), "`par_ensemble`")
})
