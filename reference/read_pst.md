# Read a PEST Control File (.pst)

Reads a PEST or PEST++ control file. The parts listed below become
tables or vectors that you can change, and
[`write_pst()`](https://max578.github.io/PESTO/reference/write_pst.md)
writes a control file with the changes and everything else as it was.

## Usage

``` r
read_pst(file)
```

## Arguments

- file:

  Character. Path to the .pst file.

## Value

A list of class `pesto_pst` containing:

- control_data:

  List of control variables: `rstfle`, `pestmode`, the counts `npar`,
  `nobs`, `npargp`, `nprior`, `nobsgp`, `ntplfle` and `ninsfle`, and
  `noptmax`

- parameter_groups:

  data.table of parameter groups

- parameters:

  data.table of parameters

- tied_parameters:

  data.table of tied parameters (`parnme`) and the parameter each is
  tied to (`partied`)

- observation_groups:

  data.table of observation groups

- observations:

  data.table of observations

- model_command:

  Character vector of model command lines

- io_files:

  data.table of file pairs: template and model input files first, then
  instruction and model output files

- prior_information:

  Character vector of prior information lines

- pestpp_options:

  Named list of `++` options

- lines:

  The file as it was read

- file:

  Path of the file

A part that the file does not have is `NULL`.

## Details

Sections that point to other files (`* parameter data external` and
similar) and the `* control data keyword` section are kept but not
parsed.

## See also

[`write_pst()`](https://max578.github.io/PESTO/reference/write_pst.md),
[`create_pest_scenario()`](https://max578.github.io/PESTO/reference/create_pest_scenario.md)

## Examples

``` r
pars <- data.table::data.table(
  parnme = c("k1", "k2", "k3"),
  partrans = c("log", "log", "none"),
  parchglim = "factor",
  parval1 = c(1.0, 0.5, 0.1),
  parlbnd = c(0.01, 0.001, 0.0),
  parubnd = c(100, 50, 1.0),
  pargp = c("hydraulic", "hydraulic", "storage")
)
obs <- data.table::data.table(
  obsnme = c("h1", "h2", "h3"),
  obsval = c(1.0, 2.0, 1.5),
  weight = c(1.0, 1.0, 0.5),
  obgnme = "head"
)
pst <- create_pest_scenario(pars, obs, model_command = "echo run")
tf <- tempfile(fileext = ".pst")
on.exit(unlink(tf), add = TRUE)
write_pst(pst, tf)
pst_back <- read_pst(tf)
pst_back$control_data$npar
#> [1] 3
pst_back$control_data$nobs
#> [1] 3
```
