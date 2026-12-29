# Run PEST++ IES (Iterative Ensemble Smoother)

Executes the pestpp-ies algorithm on a PEST control file. This is the
primary method for ensemble-based parameter estimation and uncertainty
quantification.

## Usage

``` r
pesto_ies(
  pst_file,
  exe = NULL,
  num_reals = NULL,
  noptmax = NULL,
  lambda_scale_fac = NULL,
  ies_par_en = NULL,
  extra_args = list(),
  working_dir = NULL,
  verbose = TRUE
)
```

## Arguments

- pst_file:

  Character. Path to the .pst control file.

- exe:

  Character. Path to the pestpp-ies executable. `NULL` (the default)
  resolves it from `PESTPP_IES_EXE_PATH`, then `PESTPP_BIN_DIR`, then
  the `PATH`. PESTO does not bundle PEST++; it drives an installation
  you supply.

- num_reals:

  Integer or `NULL`. Number of ensemble realisations, written to the
  control file as `ies_num_reals`. `NULL` (the default) leaves the
  control file's own value alone; PEST++ uses 50 when the file has none.

- noptmax:

  Integer or `NULL`. Maximum number of iterations, written to field 1 of
  line 7 of the control file's `* control data` section. `NULL` (the
  default) leaves the control file's own value alone.

- lambda_scale_fac:

  Numeric vector or `NULL`. Lambda multipliers, written to the control
  file as `ies_lambda_mults`. `NULL` (the default) leaves the control
  file's own value, or the PEST++ default, alone.

- ies_par_en:

  Character. Path to existing parameter ensemble file.

- extra_args:

  Named list. Additional PEST++ options, written to the control file as
  `++key(value)` lines. Keys must be PestppOptions keys – PEST++ rejects
  one it does not recognise. An option the control file already sets is
  replaced, not duplicated.

- working_dir:

  Character. Working directory for the run. Defaults to the directory
  containing the .pst file.

- verbose:

  Logical. Print stdout/stderr from pestpp-ies.

## Value

A list of class `pesto_ies_result` containing:

- phi:

  data.table of objective function values per iteration

- par_ensemble:

  Parameter ensemble of the last iteration (data.table)

- obs_ensemble:

  Observation ensemble of the last iteration (data.table)

- exit_code:

  Integer exit code from pestpp-ies

- runtime_seconds:

  Total wall-clock runtime

## Failed runs and old files

When pestpp-ies exits with a non-zero code, the call stops with an error
of class `pesto_pestpp_error`, whose `exit_code` field holds the code.
Results are read only from files that this run wrote or rewrote. Output
of an earlier run in the same directory is left in place and never
returned.

## Observation noise

PESTO runs pestpp-ies with observation noise, so that the ensemble can
be read as uncertainty. From version 5.2.10, pestpp-ies itself leaves
the noise out unless told otherwise, and its ensemble is then too
narrow. PESTO sets `ies_no_noise(false)` in the copy of the control file
that it runs, unless the control file or `extra_args` sets
`ies_no_noise`. Use `extra_args = list(ies_no_noise = "true")` for a run
without noise.

A control file with a `* control data keyword` section cannot take the
option. It runs as it is, with a warning of class
`pesto_no_noise_warning` when pestpp-ies leaves the noise out.

## Examples

``` r
# \donttest{
if (nzchar(Sys.which("pestpp-ies"))) {
  pars <- data.table::data.table(
    parnme = c("k1", "k2"), partrans = "log", parchglim = "factor",
    parval1 = c(1.0, 0.5), parlbnd = c(0.01, 0.001),
    parubnd = c(100, 50), pargp = "hydraulic"
  )
  obs <- data.table::data.table(
    obsnme = c("h1", "h2"), obsval = c(1.0, 2.0),
    weight = c(1.0, 1.0), obgnme = "head"
  )
  pst <- create_pest_scenario(pars, obs, model_command = "echo run")
  tf <- tempfile(fileext = ".pst")
  on.exit(unlink(tf), add = TRUE)
  write_pst(pst, tf)
  # "echo run" writes no model output, so PEST++ fails and says so.
  tryCatch(
    pesto_ies(tf, num_reals = 3, noptmax = 1, verbose = FALSE),
    pesto_pestpp_error = function(e) e$exit_code
  )
}
# }
```
