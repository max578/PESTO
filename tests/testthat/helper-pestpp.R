# Shared by the test files that run real PEST++ programs.

.pestpp_exe <- function(name) {
  dir <- Sys.getenv("PESTPP_BIN")
  if (nzchar(dir) && file.exists(file.path(dir, name))) {
    return(file.path(dir, name))
  }
  found <- Sys.which(name)
  if (nzchar(found)) found else ""
}

# A fresh directory per run. Base R rather than withr, to keep the test suite's
# dependency surface as it is.
.real_dir <- function(tag) {
  wd <- file.path(tempfile("pestpp_"), tag)
  dir.create(wd, recursive = TRUE)
  wd
}

# Build a complete, runnable PEST problem: a real model executable, a real
# template, a real instruction file, and a control file written by PESTO.
.real_problem <- function(wd) {
  dir.create(wd, recursive = TRUE, showWarnings = FALSE)

  writeLines(c(
    "#!/bin/sh",
    "k1=$(sed -n '1p' model.in)",
    "k2=$(sed -n '2p' model.in)",
    "awk -v a=\"$k1\" -v b=\"$k2\" 'BEGIN{printf \"%.6f\\n%.6f\\n\", 2*a+3*b, a+b}' > model.out"
  ), file.path(wd, "model.sh"))
  Sys.chmod(file.path(wd, "model.sh"), "0755")

  writeLines(c("ptf $", "$k1            $", "$k2            $"),
             file.path(wd, "model.tpl"))
  # `l1` advances one line; it is not "go to line 1".
  writeLines(c("pif $", "l1 !h1!", "l1 !h2!"), file.path(wd, "model.ins"))

  pst <- create_pest_scenario(
    parameters = data.table::data.table(
      parnme = c("k1", "k2"), partrans = "none", parchglim = "relative",
      parval1 = c(1.0, 1.0), parlbnd = c(-20, -20), parubnd = c(20, 20),
      pargp = "g", scale = 1.0, offset = 0.0, dercom = 1L
    ),
    observations = data.table::data.table(
      obsnme = c("h1", "h2"), obsval = c(13.0, 6.0),
      weight = c(1.0, 1.0), obgnme = "og"
    ),
    model_command = "./model.sh",
    template_files = data.table::data.table(tpl = "model.tpl", inp = "model.in"),
    instruction_files = data.table::data.table(ins = "model.ins", out = "model.out")
  )

  f <- file.path(wd, "m.pst")
  write_pst(pst, f)
  f
}
