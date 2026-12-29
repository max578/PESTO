# Write a PEST Control File (.pst)

Writes a `pesto_pst` object to a control file for PEST or PEST++.

## Usage

``` r
write_pst(pst, file)
```

## Arguments

- pst:

  A `pesto_pst` object, from
  [`read_pst()`](https://max578.github.io/PESTO/reference/read_pst.md)
  or
  [`create_pest_scenario()`](https://max578.github.io/PESTO/reference/create_pest_scenario.md).

- file:

  Character. Output file path.

## Value

Invisible `NULL`. File is written as a side effect.

## Details

For an object from
[`read_pst()`](https://max578.github.io/PESTO/reference/read_pst.md),
the file is the one that was read, with only your changes in it.
Sections PESTO does not know, comments and layout stay as they were, and
an unchanged object gives an identical file. The tables (`parameters`,
`observations` and the group tables), `model_command`, `io_files`,
`prior_information`, `pestpp_options` and `control_data` can be changed.
The counts in the control data follow the tables, except `ntplfle` and
`ninsfle`, which say how many rows of `io_files` are of each kind.

For an object from
[`create_pest_scenario()`](https://max578.github.io/PESTO/reference/create_pest_scenario.md),
control variables and derivative settings that the object does not hold
get common PEST values.

## See also

[`read_pst()`](https://max578.github.io/PESTO/reference/read_pst.md)

## Examples

``` r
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
file.exists(tf)
#> [1] TRUE
```
