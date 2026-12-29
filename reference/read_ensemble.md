# Read an Ensemble File

Reads an ensemble or a Jacobian that PEST or PEST++ wrote, as CSV or as
a binary file (`.jcb`, `.jco` or `.bin`).

## Usage

``` r
read_ensemble(file, format = c("csv", "binary"))
```

## Arguments

- file:

  Character. Path to the file.

- format:

  Character. `"csv"` (default) or `"binary"`.

## Value

A data.table with one row per realisation and one column per parameter
or observation. The first column, `real_name`, holds the realisation
names. For a Jacobian the rows are observations and `real_name` holds
their names.

## See also

[`write_ensemble()`](https://max578.github.io/PESTO/reference/write_ensemble.md)

## Examples

``` r
set.seed(1L)
ens <- data.table::data.table(
  real_name = sprintf("real_%02d", 1:10),
  k1 = rnorm(10, mean = 1.0, sd = 0.2),
  k2 = rnorm(10, mean = 0.5, sd = 0.1),
  k3 = rnorm(10, mean = 2.0, sd = 0.3)
)
tf <- tempfile(fileext = ".csv")
on.exit(unlink(tf), add = TRUE)
write_ensemble(ens, tf)
ens_back <- read_ensemble(tf, format = "csv")
identical(names(ens_back), names(ens))
#> [1] TRUE
nrow(ens_back) == nrow(ens)
#> [1] TRUE
```
